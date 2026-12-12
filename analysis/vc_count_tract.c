/* vc_count_tract.c -- vc_count plus a tract-opportunity histogram.
 *
 * The counting path is identical to analysis/vc_count.c. In addition, every
 * mismatch is placed in query-forward coordinates and, per query contig, each
 * GC-conserving site contributes to a joint histogram of its nearest
 * GC-changing neighbours on the left and right. That histogram is the only
 * new output; the original class counts remain the validation channel.
 *
 * This is a re-processing of existing exact-1:1 PAFs, not an aligner.
 *
 * Reads the alignment (gzipped PAF, via htslib's BGZF layer) and the two
 * assemblies (BGZF FASTA, via htslib faidx) and compares bases directly. Only
 * the alignment's own blocks are ever read: faidx seeks into the BGZF stream, so
 * nothing is decompressed wholesale and no index beyond `.fai`/`.gzi` is used.
 *
 * Every mismatch is classified into the six unordered substitutions, split into
 * GC-class-changing (AG, CT, AC, GT) and GC-class-conserving (AT, CG). gBGC acts
 * only on the former; linked selection is blind to both, so the ratio of the two
 * separates the two hypotheses. CpG context (ref C followed by G, or ref G
 * preceded by C) is counted separately: methylated-CpG deamination is
 * hypermutable and would otherwise contaminate the GC-changing signal.
 *
 * Mismatch accounting mirrors vgp500_pi.py exactly -- including its masked-X
 * handling (a run of >= mask_x_run consecutive X suppresses the token that
 * crosses the threshold and everything after it, while tokens already
 * accumulated in the open run stay counted) -- so totals reproduce the
 * committed pi artifacts to the unit.
 *
 * Sequences are fetched in bounded chunks (default 8 Mb of aligned columns) so a
 * whole-chromosome alignment record never materialises in memory at once.
 *
 * build: see analysis/build_vc_count_tract.sh
 * usage: vc_count_tract <paf.gz> <query.fa> <target.fa> [mask_x_run] [chunk_bases]
 * test:  analysis/test_vc_count_tract.sh
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <htslib/faidx.h>
#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <math.h>

#define DEF_MASK_RUN 20
#define DEF_CHUNK    8000000

#define TR_NB 25                  /* log-spaced distance bins, plus "none" */
#define TR_NONE 25                /* index for "no neighbour on this side" */

static int64_t g_hist[TR_NB+1][TR_NB+1];
static int64_t g_con_sites;
static int64_t g_hist_core[TR_NB+1][TR_NB+1];
static int64_t g_con_sites_core;

/* Core-window masks are keyed by contig name after the last '#'. */
typedef struct mask_t {
    char *name; int64_t nwin; unsigned char *core; struct mask_t *next;
} mask_t;
static mask_t *g_masks;
static const char *canon_contig(const char *s)
{
    const char *h = strrchr(s, '#');
    return h ? h + 1 : s;
}
static mask_t *mask_find_c(const char *name, int create)
{
    name = canon_contig(name);
    for (mask_t *m = g_masks; m; m = m->next)
        if (!strcmp(canon_contig(m->name), name)) return m;
    if (!create) return NULL;
    mask_t *m = calloc(1, sizeof(*m));
    m->name = strdup(name); m->next = g_masks; g_masks = m;
    return m;
}
static void load_core_masks(const char *path, int64_t W)
{
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "ERROR: cannot open core mask %s\n", path); exit(1); }
    char line[4096], name[2048];
    long long start, end;
    int cls;
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || line[0] == '\n') continue;
        int nf = sscanf(line, "%2047s %lld %lld %d", name, &start, &end, &cls);
        if (nf < 3) continue;
        if (nf == 3) cls = 1;
        mask_t *m = mask_find_c(name, 1);
        int64_t i = start / W;
        if (i < 0) continue;
        if (i >= m->nwin) {
            int64_t nw = i + 1;
            m->core = realloc(m->core, (size_t)nw);
            memset(m->core + m->nwin, 0, (size_t)(nw - m->nwin));
            m->nwin = nw;
        }
        m->core[i] = (cls != 0);
    }
    fclose(f);
}

/* log-spaced bin edges: 0 => <1bp, k => [10^((k-1)/4), 10^(k/4)) for k=1..24 */
static int tr_bin(int64_t d)
{
    if (d <= 0) return TR_NONE;
    if (d < 1)  return 0;
    double L = log10((double)d) * 4.0;      /* 4 bins per decade */
    int b = (int)L + 1;
    if (b < 0) b = 0;
    if (b >= TR_NB) b = TR_NB - 1;
    return b;
}

/* nearest-W/S distances for every conserving site in one query contig.
 * With core_only set, non-core sites are removed before neighbours are
 * found, so both the focal site and its neighbours lie in the core. */
typedef struct { int64_t p; unsigned char w; } site_t;
static int site_cmp(const void *A, const void *B)
{
    const site_t *a = A, *b = B;
    return (a->p > b->p) - (a->p < b->p);
}
static void accumulate_hist(const int64_t *pos, const unsigned char *ws,
                            const unsigned char *cs, size_t n, int core_only,
                            int64_t hist[TR_NB+1][TR_NB+1], int64_t *con_sites)
{
    size_t m = 0;
    for (size_t i = 0; i < n; i++) if (!core_only || cs[i]) m++;
    if (m == 0) return;
    site_t *s = malloc(sizeof(site_t) * m);
    size_t j = 0;
    for (size_t i = 0; i < n; i++) if (!core_only || cs[i]) {
        s[j].p = pos[i]; s[j].w = ws[i]; j++;
    }
    qsort(s, m, sizeof(site_t), site_cmp);

    size_t nws = 0;
    for (size_t i = 0; i < m; i++) if (s[i].w) nws++;
    int64_t *wsv = malloc(sizeof(int64_t) * (nws ? nws : 1));
    size_t k = 0;
    for (size_t i = 0; i < m; i++) if (s[i].w) wsv[k++] = s[i].p;
    k = 0;
    for (size_t i = 0; i < m; i++) {
        if (s[i].w) continue;
        int64_t p = s[i].p, a = -1, b = -1;
        while (k < nws && wsv[k] < p) k++;
        if (k > 0)   a = p - wsv[k-1];
        if (k < nws) b = wsv[k] - p;
        hist[tr_bin(a)][tr_bin(b)]++;
        (*con_sites)++;
    }
    free(wsv); free(s);
}

typedef struct {
    int64_t n[6];      /* AC AG AT CG CT GT */
    int64_t matches, mism, ins, dele;
    int64_t masked_cols, masked_runs;
    int64_t cpg_mism;
    int64_t cpg_n[6];    /* CpG-context mismatches per class */
    int64_t ord[4][4];   /* ordered: [target(ancestral)][query(derived)] */
    int64_t ord_cpg[4][4];
    /* per-record heterozygous sites, in target coordinate order */
    int64_t *pos; unsigned char *ws, *cs; size_t nsites, cap;
} counts_t;

static void flush_sites(counts_t *c)
{
    accumulate_hist(c->pos, c->ws, c->cs, c->nsites, 0, g_hist, &g_con_sites);
    if (c->cs)
        accumulate_hist(c->pos, c->ws, c->cs, c->nsites, 1,
                        g_hist_core, &g_con_sites_core);
    c->nsites = 0;
}

/* index order must match the CLASS[] table below */
enum { C_AC = 0, C_AG, C_AT, C_CG, C_CT, C_GT };

static inline char up(char c) { return (c >= 'a' && c <= 'z') ? (char)(c - 32) : c; }

static inline int bidx(char c)
{
    switch (up(c)) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; }
    return -1;
}

static int pair_index(char a, char b)
{
    /* canonical unordered pair -> class index; -1 when equal or non-ACGT.
     * Assemblies are soft-masked, so bases must be upper-cased first: htslib
     * returns the sequence in its original case. */
    a = up(a); b = up(b);
    char x = a < b ? a : b;
    char y = a < b ? b : a;
    if (x == 'A' && y == 'C') return C_AC;
    if (x == 'A' && y == 'G') return C_AG;
    if (x == 'A' && y == 'T') return C_AT;
    if (x == 'C' && y == 'G') return C_CG;
    if (x == 'C' && y == 'T') return C_CT;
    if (x == 'G' && y == 'T') return C_GT;
    return -1;
}

static void revcomp(char *s, int64_t n)
{
    for (int64_t i = 0, j = n - 1; i <= j; i++, j--) {
        char t = s[i]; s[i] = s[j]; s[j] = t;
    }
    for (int64_t i = 0; i < n; i++) {
        switch (s[i]) {
            case 'A': s[i] = 'T'; break;
            case 'C': s[i] = 'G'; break;
            case 'G': s[i] = 'C'; break;
            case 'T': s[i] = 'A'; break;
            case 'a': s[i] = 'T'; break;
            case 'c': s[i] = 'G'; break;
            case 'g': s[i] = 'C'; break;
            case 't': s[i] = 'A'; break;
            default: break;   /* N and friends stay as-is */
        }
    }
}

typedef struct { int64_t len; char op; } tok_t;

static int is_gc_changing(int idx) { return idx == C_AG || idx == C_CT || idx == C_AC || idx == C_GT; }

/* Walk one chunk of tokens. qi/ti are offsets into the fetched slices. */
static void walk_chunk(counts_t *c, const tok_t *toks, int nt,
                       const char *qseq, int64_t qlen,
                       const char *tseq_ext, int64_t tlen_ext, int64_t t_off,
                       int mask_x_run, int64_t *run_x, int anc_is_query,
                       int64_t q_base, int rev, int64_t t_base,
                       const unsigned char *core_mask, int64_t core_nwin,
                       int64_t core_window)
{
    int64_t qi = 0, ti = 0;
    for (int k = 0; k < nt; k++) {
        int64_t n = toks[k].len;
        char op = toks[k].op;
        if (op == 'X') {
            if (mask_x_run && *run_x + n >= mask_x_run) {
                c->masked_cols += n + ((*run_x > 0 && *run_x < mask_x_run) ? *run_x : 0);
                c->masked_runs++;
                *run_x = -n;
                qi += n; ti += n;
                continue;
            }
            *run_x = (*run_x < 0) ? 0 : *run_x + n;
            for (int64_t i = 0; i < n; i++) {
                int64_t qp = qi + i, tp = ti + i;
                if (qp >= qlen || t_off + tp >= tlen_ext) break;
                char tb = up(tseq_ext[t_off + tp]);   /* target base */
                char qb = up(qseq[qp]);               /* query base */
                int idx = pair_index(tb, qb);
                if (idx < 0) continue;              /* bases agree or non-ACGT */
                c->n[idx]++;
                {
                    int64_t gpos = rev ? q_base - qp - 1 : q_base + qp;
                    if (c->nsites == c->cap) {
                        c->cap = c->cap ? c->cap * 2 : 4096;
                        c->pos = realloc(c->pos, sizeof(int64_t) * c->cap);
                        c->ws  = realloc(c->ws,  sizeof(unsigned char) * c->cap);
                        c->cs  = realloc(c->cs,  sizeof(unsigned char) * c->cap);
                        if (!c->pos || !c->ws || !c->cs) { fprintf(stderr, "OOM\n"); exit(1); }
                    }
                    c->pos[c->nsites] = gpos;
                    c->ws[c->nsites] = (unsigned char)is_gc_changing(idx);
                    c->cs[c->nsites] = 1;
                    if (core_mask) {
                        int64_t wi = (t_base + tp) / core_window;
                        c->cs[c->nsites] = (wi >= 0 && wi < core_nwin && core_mask[wi]) ? 1 : 0;
                    }
                    c->nsites++;
                }
                /* order the pair so ord[ancestral][derived] regardless of which
                 * molecule the PAF calls query */
                char anc = anc_is_query ? qb : tb;
                char der = anc_is_query ? tb : qb;
                int ai = bidx(anc), di = bidx(der);
                if (ai >= 0 && di >= 0) c->ord[ai][di]++;
                /* CpG context from the ANCESTRAL sequence, using its flanking
                 * bases; for an ancestral query the walk runs 3'->5'. */
                char left, right;
                if (anc_is_query) {
                    int64_t l2 = qp + 1, r2 = qp - 1;
                    right = (l2 < qlen) ? up(qseq[l2]) : 0;
                    left  = (r2 >= 0)    ? up(qseq[r2]) : 0;
                } else {
                    int64_t l2 = t_off + tp - 1, r2 = t_off + tp + 1;
                    left  = (l2 >= 0 && l2 < tlen_ext) ? up(tseq_ext[l2]) : 0;
                    right = (r2 >= 0 && r2 < tlen_ext) ? up(tseq_ext[r2]) : 0;
                }
                if ((anc == 'C' && right == 'G') || (anc == 'G' && left == 'C')) {
                    c->cpg_mism++;
                    c->cpg_n[idx]++;
                    if (ai >= 0 && di >= 0) c->ord_cpg[ai][di]++;
                }
            }
            c->mism += n;
            qi += n; ti += n;
        } else {
            *run_x = 0;
            if (op == '=')       { c->matches += n; qi += n; ti += n; }
            else if (op == 'I')  { c->ins += n;     qi += n; }
            else if (op == 'D')  { c->dele += n;    ti += n; }
            /* N/S/H/P: not emitted in cg cigars; ignore for counting */
        }
    }
}

/**
 * Map a PAF sequence name onto the FASTA.
 *
 * The alignments name sequences `<ASSEMBLY>#<hap_idx>#<CONTIG>`. Sources differ:
 * the alt-haplotype copy uses that exact form, while NCBI `_genomic.fna.gz`
 * files use the bare contig accession. Try verbatim first, then the segment
 * after the last '#'.
 *
 * Returns a pointer to `nm` or to `buf` (filled with the stripped name), or NULL.
 */
static const char *resolve_name(faidx_t *fai, const char *nm, char *buf, size_t bufsz)
{
    if (faidx_seq_len64(fai, nm) >= 0) return nm;
    const char *hash = strrchr(nm, '#');
    if (hash && hash[1]) {
        snprintf(buf, bufsz, "%s", hash + 1);
        if (faidx_seq_len64(fai, buf) >= 0) return buf;
    }
    return NULL;
}

static int64_t fetch(faidx_t *fai, const char *name, int64_t beg, int64_t end,
                     char **out, const char *what, const char *file)
{
    /* faidx is 0-based, end-exclusive. htslib dereferences the length out-param
     * unconditionally, so a real pointer must be supplied. */
    *out = NULL;
    if (end <= beg) return 0;
    int64_t got = 0;
    char *s = faidx_fetch_seq64(fai, name, beg, end - 1, &got);
    if (!s) {
        fprintf(stderr, "ERROR: %s fetch failed: %s [%s] %" PRId64 "-%" PRId64 " in %s\n",
                what, name, what, beg, end, file);
        return -1;
    }
    *out = s;
    return got;
}

int main(int argc, char **argv)
{
    if (argc < 4) {
        fprintf(stderr, "usage: %s <paf.gz> <query.fa> <target.fa> [mask_x_run] [chunk] [ancestral] [core.bed|none] [core_window]\n", argv[0]);
        return 2;
    }
    const char *paf_path = argv[1];
    const char *q_path   = argv[2];
    const char *t_path   = argv[3];
    int mask_x_run = (argc > 4) ? atoi(argv[4]) : DEF_MASK_RUN;
    int64_t chunk  = (argc > 5) ? atoll(argv[5]) : DEF_CHUNK;
    const char *core_path = (argc > 7 && strcmp(argv[7], "none") != 0) ? argv[7] : NULL;
    int64_t core_window = (argc > 8) ? atoll(argv[8]) : 1000000;
    if (core_path) load_core_masks(core_path, core_window);
    /* which side is the ANCESTRAL sequence: "target" (default) or "query".
     * CpG context must always be evaluated on the ancestral molecule, otherwise
     * the CpG mask silently depends on which direction the PAF happens to be
     * stored -- an inconsistency that affected 80% of species in practice. */
    int anc_is_query = 0;
    if (argc > 6) anc_is_query = (strcmp(argv[6], "query") == 0);

    faidx_t *qfai = fai_load3(q_path, NULL, NULL, FAI_CREATE);
    if (!qfai) { fprintf(stderr, "ERROR: cannot load %s\n", q_path); return 1; }
    faidx_t *tfai = fai_load3(t_path, NULL, NULL, FAI_CREATE);
    if (!tfai) { fprintf(stderr, "ERROR: cannot load %s\n", t_path); return 1; }

    BGZF *fp = bgzf_open(paf_path, "r");
    if (!fp) { fprintf(stderr, "ERROR: cannot open %s\n", paf_path); return 1; }

    counts_t c; memset(&c, 0, sizeof c);
    int64_t run_x = 0, records = 0;

    kstring_t line = {0, 0, NULL};
    char *last_q = NULL, *last_t = NULL, *tdone = NULL;
    char **seen = NULL;
    int nseen = 0;
    int64_t last_qlen = 0, last_tlen = 0;

    while (bgzf_getline(fp, '\n', &line) >= 0) {
        if (line.l == 0 || line.s[0] == '#') continue;
        /* PAF records here carry up to 17 fields (dv/df/cg/st and friends),
         * and cg:Z is not always within the first 16, so keep a generous
         * cap. Splitting is destructive, so the strstr fallback below only
         * works when the cap is high enough to reach the tag. */
        char *f[64]; int nf = 0;
        char *p = line.s;
        while (nf < 64 && p && *p) {
            f[nf++] = p;
            char *tab = strchr(p, '\t');
            if (tab) { *tab = '\0'; p = tab + 1; } else break;
        }
        if (nf < 12) continue;

        const char *qname = f[0], *tname = f[5];
        int64_t q_start = atoll(f[2]), q_end = atoll(f[3]);
        int64_t t_start = atoll(f[7]);
        int rev = (f[4][0] == '-');

        /* cg:Z cigar */
        char *cigar = NULL;
        for (int i = 12; i < nf; i++) {
            if (strncmp(f[i], "cg:Z:", 5) == 0) { cigar = f[i] + 5; break; }
        }
        /* the last field has no trailing tab, so nf may stop at 12; scan rest */
        if (!cigar) {
            char *q = line.s;
            char *hit = strstr(q, "\tcg:Z:");
            if (hit) cigar = hit + 6;
        }
        if (!cigar) continue;

        /* refresh cached sequence names/lengths when the PAF name changes */
        char qbuf[256], tbuf[256];
        const char *qres = resolve_name(qfai, qname, qbuf, sizeof qbuf);
        const char *tres = resolve_name(tfai, tname, tbuf, sizeof tbuf);
        if (!qres) { fprintf(stderr, "ERROR: %s not in %s (tried bare %s)\n",
                             qname, q_path, strrchr(qname, '#') ? strrchr(qname, '#') + 1 : "-"); return 1; }
        if (!tres) { fprintf(stderr, "ERROR: %s not in %s (tried bare %s)\n",
                             tname, t_path, strrchr(tname, '#') ? strrchr(tname, '#') + 1 : "-"); return 1; }
        if (!last_q || strcmp(last_q, qres) != 0) {
            int64_t l = faidx_seq_len64(qfai, qres);
            if (l < 0) { fprintf(stderr, "ERROR: %s not in %s\n", qres, q_path); return 1; }
            free(last_q); last_q = strdup(qres); last_qlen = l;
        }
        if (!last_t || strcmp(last_t, tres) != 0) {
            int64_t l = faidx_seq_len64(tfai, tres);
            if (l < 0) { fprintf(stderr, "ERROR: %s not in %s\n", tres, t_path); return 1; }
            free(last_t); last_t = strdup(tres); last_tlen = l;
        }
        qname = qres; tname = tres;

        /* Flush the previous query contig BEFORE adding this record's sites. */
        if (!tdone) {
            tdone = strdup(qname);
            seen = realloc(seen, sizeof(char *) * (nseen + 1));
            seen[nseen++] = strdup(qname);
        } else if (strcmp(tdone, qname) != 0) {
            flush_sites(&c);
            for (int si = 0; si < nseen; si++)
                if (!strcmp(seen[si], qname)) {
                    fprintf(stderr, "ERROR: query contig %s is not contiguous in PAF\n", qname);
                    return 1;
                }
            free(tdone); tdone = strdup(qname);
            seen = realloc(seen, sizeof(char *) * (nseen + 1));
            seen[nseen++] = strdup(qname);
        }

        const unsigned char *core_mask = NULL;
        int64_t core_nwin = 0;
        if (core_path) {
            mask_t *cm = mask_find_c(tname, 0);
            if (!cm) {
                fprintf(stderr, "ERROR: no core mask for target contig %s\n", tname);
                return 1;
            }
            core_mask = cm->core; core_nwin = cm->nwin;
        }

        records++;

        /* record-level cursors: query in forward coords, target forward */
        int64_t q_fwd = rev ? q_end : q_start;   /* '-' walks downward */
        int64_t t_fwd = t_start;

        tok_t *toks = malloc(sizeof(tok_t) * 4096);
        int cap = 4096, nt = 0;
        int64_t chunk_q = 0, chunk_t = 0;

        char *cp = cigar;
        while (*cp) {
            char *endp = NULL;
            long long n = strtoll(cp, &endp, 10);
            if (endp == cp) { cp++; continue; }
            char op = *endp;
            if (!op) break;
            cp = endp + 1;
            int64_t remaining = n;
            while (remaining > 0) {
                int64_t room_q = chunk - chunk_q;
                int64_t room_t = chunk - chunk_t;
                int64_t room = room_q < room_t ? room_q : room_t;
                if (room <= 0) room = 1;
                int64_t take = remaining < room ? remaining : room;

                if (nt == cap) { cap *= 2; toks = realloc(toks, sizeof(tok_t) * cap); }
                toks[nt].len = take; toks[nt].op = op; nt++;
                if (op == '=' || op == 'X') { chunk_q += take; chunk_t += take; }
                else if (op == 'I') chunk_q += take;
                else if (op == 'D') chunk_t += take;
                remaining -= take;

                if (chunk_q >= chunk || chunk_t >= chunk || remaining == 0) {
                    if (chunk_q == 0 && chunk_t == 0) continue;
                    /* fetch the chunk: query forward slice, rc'd when rev */
                    int64_t qlo, qhi;
                    if (rev) { qhi = q_fwd; qlo = q_fwd - chunk_q; }
                    else     { qlo = q_fwd; qhi = q_fwd + chunk_q; }
                    char *qs = NULL;
                    int64_t qgot = 0;
                    if (chunk_q > 0) {
                        qgot = fetch(qfai, qname, qlo, qhi, &qs, "query", q_path);
                        if (qgot < 0) return 1;
                        if (rev) revcomp(qs, qgot);
                    }
                    /* target slice with one extra base either side for CpG */
                    int64_t tlo = t_fwd - 1; if (tlo < 0) tlo = 0;
                    int64_t thi = t_fwd + chunk_t + 1; if (thi > last_tlen) thi = last_tlen;
                    char *ts = NULL;
                    int64_t tgot = fetch(tfai, tname, tlo, thi, &ts, "target", t_path);
                    if (tgot < 0) return 1;
                    int64_t t_off = t_fwd - tlo;

                                   walk_chunk(&c, toks, nt, qs, qgot, ts, tgot, t_off, mask_x_run, &run_x,
                               anc_is_query, q_fwd, rev, t_fwd, core_mask,
                               core_nwin, core_window);
                    free(qs); free(ts);
                    if (rev) q_fwd = qlo; else q_fwd = qhi;
                    t_fwd += chunk_t;
                    nt = 0; chunk_q = 0; chunk_t = 0;
                }
            }
        }
        free(toks);

    }

    /* final flush */
    flush_sites(&c);
    free(tdone);
    for (int si = 0; si < nseen; si++) free(seen[si]);
    free(seen);
    free(line.s); free(last_q); free(last_t);
    free(c.pos); free(c.ws); free(c.cs);
    bgzf_close(fp);
    fai_destroy(qfai); fai_destroy(tfai);

    int64_t target_cols = c.matches + c.mism + c.dele;
    int64_t gc_chg = c.n[C_AG] + c.n[C_CT] + c.n[C_AC] + c.n[C_GT];
    int64_t gc_con = c.n[C_AT] + c.n[C_CG];
    int64_t classified = gc_chg + gc_con;

    /* TSV: one row per direction */
    printf("records\t%" PRId64 "\n", records);
    printf("matches\t%" PRId64 "\n", c.matches);
    printf("mismatches\t%" PRId64 "\n", c.mism);
    printf("insertions\t%" PRId64 "\n", c.ins);
    printf("deletions\t%" PRId64 "\n", c.dele);
    printf("target_cols\t%" PRId64 "\n", target_cols);
    printf("masked_cols\t%" PRId64 "\n", c.masked_cols);
    printf("masked_runs\t%" PRId64 "\n", c.masked_runs);
    printf("cpg_mismatches\t%" PRId64 "\n", c.cpg_mism);
    printf("gc_changing\t%" PRId64 "\n", gc_chg);
    printf("gc_conserving\t%" PRId64 "\n", gc_con);
    printf("classified\t%" PRId64 "\n", classified);
    printf("unclassified\t%" PRId64 "\n", c.mism - classified);
    printf("n_AC\t%" PRId64 "\n", c.n[C_AC]);
    printf("n_AG\t%" PRId64 "\n", c.n[C_AG]);
    printf("n_AT\t%" PRId64 "\n", c.n[C_AT]);
    printf("n_CG\t%" PRId64 "\n", c.n[C_CG]);
    printf("n_CT\t%" PRId64 "\n", c.n[C_CT]);
    printf("n_GT\t%" PRId64 "\n", c.n[C_GT]);
    printf("cpg_AC\t%" PRId64 "\n", c.cpg_n[C_AC]);
    printf("cpg_AG\t%" PRId64 "\n", c.cpg_n[C_AG]);
    printf("cpg_AT\t%" PRId64 "\n", c.cpg_n[C_AT]);
    printf("cpg_CG\t%" PRId64 "\n", c.cpg_n[C_CG]);
    printf("cpg_CT\t%" PRId64 "\n", c.cpg_n[C_CT]);
    printf("cpg_GT\t%" PRId64 "\n", c.cpg_n[C_GT]);
    if (target_cols > 0) {
        printf("pi_snv\t%.10f\n", (double)c.mism / (double)target_cols);
        printf("con_sites\t%" PRId64 "\n", g_con_sites);
        for (int ia = 0; ia <= TR_NB; ia++)
            for (int ib = 0; ib <= TR_NB; ib++)
                if (g_hist[ia][ib])
                    printf("tract\t%d\t%d\t%" PRId64 "\n", ia, ib, g_hist[ia][ib]);
        printf("core_con_sites\t%" PRId64 "\n", g_con_sites_core);
        for (int ia = 0; ia <= TR_NB; ia++)
            for (int ib = 0; ib <= TR_NB; ib++)
                if (g_hist_core[ia][ib])
                    printf("core_tract\t%d\t%d\t%" PRId64 "\n", ia, ib, g_hist_core[ia][ib]);
        printf("pi_gc_changing\t%.10f\n", (double)gc_chg / (double)target_cols);
        printf("pi_gc_conserving\t%.10f\n", (double)gc_con / (double)target_cols);
    }
    if (classified > 0) printf("f_gc_changing\t%.8f\n", (double)gc_chg / (double)classified);
    /* ---- polarized counts: ord[ancestral][derived], outgroup supplied as target ---- */
    static const char *BN = "ACGT";
    int64_t up_all = 0, dn_all = 0, up_nc = 0, dn_nc = 0;
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
        if (i == j) continue;
        printf("ord_%c_to_%c\t%" PRId64 "\n", BN[i], BN[j], c.ord[i][j]);
        printf("ordcpg_%c_to_%c\t%" PRId64 "\n", BN[i], BN[j], c.ord_cpg[i][j]);
        int weak_i = (i == 0 || i == 3), weak_j = (j == 0 || j == 3);
        if (weak_i && !weak_j) { up_all += c.ord[i][j]; up_nc += c.ord[i][j] - c.ord_cpg[i][j]; }
        if (!weak_i && weak_j) { dn_all += c.ord[i][j]; dn_nc += c.ord[i][j] - c.ord_cpg[i][j]; }
    }
    printf("gc_up\t%" PRId64 "\n", up_all);
    printf("gc_down\t%" PRId64 "\n", dn_all);
    printf("gc_up_noncpg\t%" PRId64 "\n", up_nc);
    printf("gc_down_noncpg\t%" PRId64 "\n", dn_nc);
    if (up_all + dn_all > 0)
        printf("asym\t%.8f\n", (double)(up_all - dn_all) / (double)(up_all + dn_all));
    if (up_nc + dn_nc > 0)
        printf("asym_noncpg\t%.8f\n", (double)(up_nc - dn_nc) / (double)(up_nc + dn_nc));
    /* CpG-excluded: methylated-CpG deamination is hypermutable and strongly
     * GC->AT biased, so those sites must be removed before the GC-changing
     * fraction can be read as a gBGC signal. */
    int64_t cpg_total = 0;
    for (int i = 0; i < 6; i++) cpg_total += c.cpg_n[i];
    int64_t gc_chg_nc = gc_chg - (c.cpg_n[C_AG] + c.cpg_n[C_CT] + c.cpg_n[C_AC] + c.cpg_n[C_GT]);
    int64_t gc_con_nc = gc_con - (c.cpg_n[C_AT] + c.cpg_n[C_CG]);
    int64_t classified_nc = gc_chg_nc + gc_con_nc;
    printf("noncpg_classified\t%" PRId64 "\n", classified_nc);
    printf("noncpg_gc_changing\t%" PRId64 "\n", gc_chg_nc);
    printf("noncpg_gc_conserving\t%" PRId64 "\n", gc_con_nc);
    if (classified_nc > 0) printf("f_gc_changing_noncpg\t%.8f\n", (double)gc_chg_nc / (double)classified_nc);
    if (target_cols > 0) {
        printf("pi_gc_changing_noncpg\t%.10f\n", (double)gc_chg_nc / (double)target_cols);
        printf("pi_gc_conserving_noncpg\t%.10f\n", (double)gc_con_nc / (double)target_cols);
    }
    return 0;
}
