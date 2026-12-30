/* matched_site_stats.c -- exact matched-coordinate GC and diversity assay.
 *
 * Reads one direction PAF (with cg:Z: CIGAR) and bgzip/faidx-indexed query
 * and target FASTA files.  Reports base counts on identical callable aligned
 * coordinates, excluding CIGAR gaps, non-ACGT bases and repeated coordinates
 * (coordinates covered by >1 PAF alignment span in that direction), and
 * separately over the legacy two-compartment core windows supplied as an
 * interval file (contig start end for core windows, target coordinates).
 *
 * Output: one tab-separated line with header, written to stdout.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <htslib/faidx.h>
#include <htslib/bgzf.h>
#include <htslib/hts.h>

static inline char up(char c) { return (c >= 'a' && c <= 'z') ? (char)(c - 32) : c; }
static inline int is_acgt(char c) { return c=='A'||c=='C'||c=='G'||c=='T'; }
static inline int is_gc(char c) { return c=='G'||c=='C'; }
static void revcomp(char *s, int64_t n) {
    for (int64_t i=0,j=n-1;i<=j;i++,j--) { char t=s[i]; s[i]=s[j]; s[j]=t; }
    for (int64_t i=0;i<n;i++) switch (s[i]) {
        case 'A': s[i]='T'; break; case 'C': s[i]='G'; break;
        case 'G': s[i]='C'; break; case 'T': s[i]='A'; break;
        case 'a': s[i]='T'; break; case 'c': s[i]='G'; break;
        case 'g': s[i]='C'; break; case 't': s[i]='A'; break;
        default: break;
    }
}
static const char *resolve_name(faidx_t *fai, const char *nm, char *buf, size_t bufsz) {
    if (faidx_seq_len64(fai, nm) >= 0) return nm;
    const char *h = strrchr(nm, '#');
    if (h && h[1]) { snprintf(buf, bufsz, "%s", h+1); if (faidx_seq_len64(fai, buf) >= 0) return buf; }
    return NULL;
}
static const char *canonical_name(const char *nm) {
    const char *h = strrchr(nm, '#');
    return (h && h[1]) ? h+1 : nm;
}

typedef struct { char *name; int64_t pos; int delta; } event_t;
typedef struct { event_t *v; size_t n, cap; } evec_t;
typedef struct { int64_t start, end; } interval_t;
typedef struct { interval_t *v; size_t n, cap; } ivec_t;
typedef struct { char *name; ivec_t iv; } contig_t;
typedef struct { contig_t *v; size_t n, cap; } cvec_t;

static void epush(evec_t *e, char *name, int64_t pos, int delta) {
    if (e->n == e->cap) { e->cap = e->cap ? 2*e->cap : 1024; e->v = realloc(e->v, e->cap*sizeof(event_t)); }
    e->v[e->n].name = name; e->v[e->n].pos = pos; e->v[e->n].delta = delta; e->n++;
}
static void ipush(ivec_t *iv, int64_t s, int64_t e) {
    if (e <= s) return;
    if (iv->n && iv->v[iv->n-1].end == s) { iv->v[iv->n-1].end = e; return; }
    if (iv->n == iv->cap) { iv->cap = iv->cap ? 2*iv->cap : 128; iv->v = realloc(iv->v, iv->cap*sizeof(interval_t)); }
    iv->v[iv->n].start = s; iv->v[iv->n].end = e; iv->n++;
}
static int cmp_interval(const void *a, const void *b) {
    const interval_t *x=a, *y=b;
    if (x->start < y->start) return -1; if (x->start > y->start) return 1;
    if (x->end < y->end) return -1; if (x->end > y->end) return 1;
    return 0;
}
static void sort_merge_ivec(ivec_t *iv) {
    if (!iv || iv->n <= 1) return;
    qsort(iv->v, iv->n, sizeof(interval_t), cmp_interval);
    size_t w=0;
    for (size_t i=0;i<iv->n;i++) {
        if (w>0 && iv->v[i].start <= iv->v[w-1].end) {
            if (iv->v[i].end > iv->v[w-1].end) iv->v[w-1].end = iv->v[i].end;
        } else {
            iv->v[w++] = iv->v[i];
        }
    }
    iv->n = w;
}
static int cmp_event(const void *a, const void *b) {
    const event_t *x=a, *y=b; int c=strcmp(x->name,y->name);
    if (c) return c;
    if (x->pos < y->pos) return -1; if (x->pos > y->pos) return 1;
    return x->delta - y->delta;
}
static void add_contig_interval(cvec_t *cv, const char *name, int64_t s, int64_t e) {
    for (size_t i=0;i<cv->n;i++) if (!strcmp(cv->v[i].name,name)) { ipush(&cv->v[i].iv,s,e); return; }
    if (cv->n == cv->cap) { cv->cap = cv->cap ? 2*cv->cap : 64; cv->v = realloc(cv->v, cv->cap*sizeof(contig_t)); }
    contig_t *c = &cv->v[cv->n++]; c->name = strdup(name); c->iv.v=NULL; c->iv.n=0; c->iv.cap=0; ipush(&c->iv,s,e);
}
static contig_t *find_contig(cvec_t *cv, const char *name) {
    size_t lo=0, hi=cv->n;
    while (lo < hi) { size_t mid=(lo+hi)/2; int c=strcmp(cv->v[mid].name,name); if (c<0) lo=mid+1; else if (c>0) hi=mid; else return &cv->v[mid]; }
    return NULL;
}
static int cmp_contig(const void *a, const void *b) { return strcmp(((const contig_t*)a)->name, ((const contig_t*)b)->name); }
static void finalize_unique(evec_t *ev, cvec_t *out, int64_t *repeat_bases) {
    if (ev->n == 0) return;
    qsort(ev->v, ev->n, sizeof(event_t), cmp_event);
    size_t i=0;
    while (i < ev->n) {
        const char *name = ev->v[i].name;
        int cov=0; int64_t prev=ev->v[i].pos; int64_t rep=0;
        ivec_t iv = {0};
        while (i < ev->n && !strcmp(ev->v[i].name,name)) {
            int64_t pos = ev->v[i].pos; int delta=0;
            while (i < ev->n && !strcmp(ev->v[i].name,name) && ev->v[i].pos==pos) { delta += ev->v[i].delta; i++; }
            if (pos > prev) {
                if (cov == 1) ipush(&iv, prev, pos);
                if (cov > 1) rep += (pos - prev);
            }
            cov += delta; prev = pos;
        }
        if (iv.n) {
            if (out->n == out->cap) { out->cap = out->cap ? 2*out->cap : 64; out->v = realloc(out->v, out->cap*sizeof(contig_t)); }
            out->v[out->n].name = strdup(name); out->v[out->n].iv = iv; out->n++;
        }
        *repeat_bases += rep;
    }
    qsort(out->v, out->n, sizeof(contig_t), cmp_contig);
}

/* Append offsets in [0,len) whose forward coordinate lies in disjoint sorted
 * coordinate intervals. rev!=0 maps forward coordinate x to offset (hi-1-x). */
static void coord_to_offsets(contig_t *ct, int64_t f_lo, int64_t f_hi, int rev,
                             int64_t len, ivec_t *out, int64_t *covered) {
    out->n = 0; *covered = 0;
    if (!ct || len <= 0) return;
    size_t lo=0, hi=ct->iv.n;
    while (lo<hi) { size_t mid=(lo+hi)/2; if (ct->iv.v[mid].end <= f_lo) lo=mid+1; else hi=mid; }
    for (size_t j=lo; j<ct->iv.n && ct->iv.v[j].start < f_hi; j++) {
        int64_t a = ct->iv.v[j].start > f_lo ? ct->iv.v[j].start : f_lo;
        int64_t b = ct->iv.v[j].end < f_hi ? ct->iv.v[j].end : f_hi;
        if (b <= a) continue;
        int64_t oa, ob;
        if (!rev) { oa = a - f_lo; ob = b - f_lo; }
        else { oa = f_hi - b; ob = f_hi - a; }
        if (oa < 0) oa=0; if (ob > len) ob=len; if (ob > oa) ipush(out, oa, ob);
    }
    for (size_t j=0;j<out->n;j++) *covered += out->v[j].end - out->v[j].start;
    sort_merge_ivec(out);
}
static void intersect_ivecs(const ivec_t *a, const ivec_t *b, ivec_t *out) {
    out->n = 0; size_t i=0,j=0;
    while (i<a->n && j<b->n) {
        int64_t s = a->v[i].start > b->v[j].start ? a->v[i].start : b->v[j].start;
        int64_t e = a->v[i].end < b->v[j].end ? a->v[i].end : b->v[j].end;
        if (e>s) ipush(out,s,e);
        if (a->v[i].end < b->v[j].end) i++; else j++;
    }
}

typedef struct {
    int64_t raw_matched, unique_matched, repeat_excluded;
    int64_t q_repeat_excluded, t_repeat_excluded;
    int64_t gap_q, gap_t, ambiguous;
    int64_t callable, qgc, tgc, mismatches, gcchg, gccons;
    int64_t core_callable, core_qgc, core_tgc, core_mm, core_gcchg, core_gccons;
    int64_t cigar_eq_columns, cigar_x_columns, masked_x20_columns, masked_x20_runs;
} stats_t;

static void process_range(const char *qseq, const char *tseq, int64_t qgot, int64_t tgot,
                          int64_t qi, int64_t ti, int64_t a, int64_t b, int core, stats_t *st) {
    for (int64_t k=a; k<b; k++) {
        int64_t qx = qi+k, tx = ti+k;
        if (qx < 0 || qx >= qgot || tx < 0 || tx >= tgot) { st->ambiguous++; continue; }
        char q = up(qseq[qx]), t = up(tseq[tx]);
        if (!is_acgt(q) || !is_acgt(t)) { st->ambiguous++; continue; }
        st->callable++;
        int qg = is_gc(q), tg = is_gc(t);
        st->qgc += qg; st->tgc += tg;
        int diff = (q != t);
        st->mismatches += diff;
        int gcchg = diff && (qg != tg);
        int gccons = diff && (qg == tg);
        st->gcchg += gcchg; st->gccons += gccons;
        if (core) {
            st->core_callable++; st->core_qgc += qg; st->core_tgc += tg;
            st->core_mm += diff; st->core_gcchg += gcchg; st->core_gccons += gccons;
        }
    }
}

/* Collect query/target alignment spans from one PAF for repeated-coordinate
 * exclusion.  May be called for the stats PAF itself or for full alignment
 * PAFs when the stats PAF is a subset (e.g. shared exact/SweepGA records). */
static long collect_spans(const char *path, faidx_t *qfai, faidx_t *tfai,
                          evec_t *qev, evec_t *tev) {
    BGZF *fp = bgzf_open(path, "r");
    if (!fp) { fprintf(stderr, "cannot open repeat paf %s\n", path); exit(1); }
    kstring_t line = {0,0,NULL};
    long nrec = 0;
    while (bgzf_getline(fp,'\n',&line) >= 0) {
        if (line.l==0 || line.s[0]=='#') continue;
        char *f[64]; int nf=0; char *p=line.s;
        while (nf<64 && p && *p) { f[nf++]=p; char *tab=strchr(p,'\t'); if (tab){*tab='\0';p=tab+1;} else break; }
        if (nf<12) continue;
        char qbuf[512], tbuf[512];
        const char *qn=resolve_name(qfai,f[0],qbuf,sizeof qbuf);
        const char *tn=resolve_name(tfai,f[5],tbuf,sizeof tbuf);
        if (!qn || !tn) continue;
        int64_t qs=atoll(f[2]), qe=atoll(f[3]), ts=atoll(f[7]), te=atoll(f[8]);
        epush(qev, strdup(qn), qs, +1); epush(qev, strdup(qn), qe, -1);
        epush(tev, strdup(tn), ts, +1); epush(tev, strdup(tn), te, -1);
        nrec++;
    }
    free(line.s); bgzf_close(fp);
    return nrec;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: %s <paf> <query.fa> <target.fa> <core_windows.tsv> [direction]\n", argv[0]);
        return 2;
    }
    const char *paf_path=argv[1], *q_path=argv[2], *t_path=argv[3], *core_path=argv[4];
    const char *direction = argc > 5 ? argv[5] : "";
    faidx_t *qfai = fai_load3(q_path, NULL, NULL, FAI_CREATE);
    faidx_t *tfai = fai_load3(t_path, NULL, NULL, FAI_CREATE);
    if (!qfai || !tfai) { fprintf(stderr, "faidx load failed\n"); return 1; }
    cvec_t core; memset(&core,0,sizeof core);
    FILE *cf = fopen(core_path, "r");
    if (!cf) { fprintf(stderr, "cannot open core windows %s\n", core_path); return 1; }
    char cline[1024];
    while (fgets(cline,sizeof cline,cf)) {
        char nm[512]; long long s,e;
        if (sscanf(cline, "%511s %lld %lld", nm, &s, &e) == 3) add_contig_interval(&core, canonical_name(nm), s, e);
    }
    fclose(cf);
    qsort(core.v, core.n, sizeof(contig_t), cmp_contig);

    /* Optional repeat-mask PAFs: argv[6] and argv[7] ("-" or omitted means
     * use the stats PAF itself).  Used for shared-coordinate assays so that
     * uniqueness is evaluated against the complete branch alignments, not
     * only the extracted subset. */
    const char *repeat1 = (argc > 6 && strcmp(argv[6], "-") != 0) ? argv[6] : paf_path;
    const char *repeat2 = (argc > 7 && strcmp(argv[7], "-") != 0) ? argv[7] : NULL;
    evec_t qev={0}, tev={0};
    long repeat_records = collect_spans(repeat1, qfai, tfai, &qev, &tev);
    if (repeat2 && strcmp(repeat2, repeat1) != 0)
        repeat_records += collect_spans(repeat2, qfai, tfai, &qev, &tev);
    cvec_t quniq={0}, tuniq={0}; int64_t qrep=0, trep=0;
    finalize_unique(&qev, &quniq, &qrep);
    finalize_unique(&tev, &tuniq, &trep);

    stats_t st; memset(&st,0,sizeof st);
    long records=0, used_records=0, skipped=0;
    int64_t run_x_mask=0;   /* vc_count_tract mask_x_run=20 token state */
    kstring_t line = {0,0,NULL};
    BGZF *fp = bgzf_open(paf_path, "r");
    if (!fp) { fprintf(stderr, "open paf failed\n"); return 1; }
    while (bgzf_getline(fp,'\n',&line) >= 0) {
        if (line.l==0 || line.s[0]=='#') continue;
        char *f[64]; int nf=0; char *p=line.s;
        while (nf<64 && p && *p) { f[nf++]=p; char *tab=strchr(p,'\t'); if (tab){*tab='\0';p=tab+1;} else break; }
        if (nf<12) continue;
        records++;
        char *cigar=NULL; for (int i=12;i<nf;i++) if (!strncmp(f[i],"cg:Z:",5)) { cigar=f[i]+5; break; }
        if (!cigar) { skipped++; continue; }
        char qbuf[512], tbuf[512];
        const char *qn=resolve_name(qfai,f[0],qbuf,sizeof qbuf);
        const char *tn=resolve_name(tfai,f[5],tbuf,sizeof tbuf);
        if (!qn || !tn) { skipped++; continue; }
        int64_t qs=atoll(f[2]), qe=atoll(f[3]), ts=atoll(f[7]), te=atoll(f[8]);
        int rev = (f[4][0]=='-');
        int64_t qgot=0, tgot=0;
        char *qseq=faidx_fetch_seq64(qfai,qn,qs,qe-1,&qgot);
        char *tseq=faidx_fetch_seq64(tfai,tn,ts,te-1,&tgot);
        if (!qseq || !tseq) { free(qseq); free(tseq); skipped++; continue; }
        if (rev) revcomp(qseq,qgot);
        used_records++;
        contig_t *qct=find_contig(&quniq,qn), *tct=find_contig(&tuniq,tn), *cct=find_contig(&core,canonical_name(tn));
        int64_t qi=0, ti=0;
        char *cp=cigar;
        while (*cp) {
            char *ep=NULL; long long len=strtoll(cp,&ep,10);
            if (ep==cp) { cp++; continue; }
            char op=*ep; if (!op) break; cp=ep+1;
            int64_t L=(int64_t)len;
            if (op=='=' || op=='X') {
                if (op=='=') {
                    st.cigar_eq_columns += L;
                    run_x_mask = 0;
                } else { /* X token: record source vc_count_tract mask_x_run=20 token rule */
                    st.cigar_x_columns += L;
                    if (run_x_mask + L >= 20) {
                        st.masked_x20_columns += L + ((run_x_mask > 0 && run_x_mask < 20) ? run_x_mask : 0);
                        st.masked_x20_runs++;
                        run_x_mask = -L;
                    } else {
                        run_x_mask = (run_x_mask < 0) ? 0 : run_x_mask + L;
                    }
                }
                st.raw_matched += L;
                /* forward coordinate spans of this match run */
                int64_t qflo = rev ? qe - qi - L : qs + qi;
                int64_t qfhi = rev ? qe - qi : qs + qi + L;
                int64_t tflo = ts + ti, tfhi = ts + ti + L;
                ivec_t qoff={0}, toff={0}, surv={0}, curoff={0};
                int64_t qcov=0, tcov=0, ccov=0;
                coord_to_offsets(qct, qflo, qfhi, rev, L, &qoff, &qcov);
                coord_to_offsets(tct, tflo, tfhi, 0, L, &toff, &tcov);
                st.q_repeat_excluded += L - qcov;
                st.t_repeat_excluded += L - tcov;
                intersect_ivecs(&qoff,&toff,&surv);
                int64_t us=0; for (size_t j=0;j<surv.n;j++) us += surv.v[j].end-surv.v[j].start;
                st.unique_matched += us;
                st.repeat_excluded += L - us;
                if (us > 0) {
                    coord_to_offsets(cct, tflo, tfhi, 0, L, &curoff, &ccov);
                    size_t cj=0;
                    for (size_t j=0;j<surv.n;j++) {
                        int64_t pos=surv.v[j].start, b=surv.v[j].end;
                        while (cj<curoff.n && curoff.v[cj].end <= pos) cj++;
                        while (pos < b) {
                            while (cj<curoff.n && curoff.v[cj].end <= pos) cj++;
                            if (cj<curoff.n && curoff.v[cj].start < b) {
                                int64_t s=curoff.v[cj].start > pos ? curoff.v[cj].start : pos;
                                int64_t e=curoff.v[cj].end < b ? curoff.v[cj].end : b;
                                if (s>pos) process_range(qseq,tseq,qgot,tgot,qi,ti,pos,s,0,&st);
                                process_range(qseq,tseq,qgot,tgot,qi,ti,s,e,1,&st);
                                pos=e; if (cj<curoff.n && pos>=curoff.v[cj].end) cj++;
                            } else {
                                process_range(qseq,tseq,qgot,tgot,qi,ti,pos,b,0,&st);
                                pos=b;
                            }
                        }
                    }
                }
                free(qoff.v); free(toff.v); free(surv.v); free(curoff.v);
                qi += L; ti += L;
            } else {
                run_x_mask = 0;
                if (op=='I') { st.gap_q += L; qi += L; }
                else if (op=='D') { st.gap_t += L; ti += L; }
                else if (op=='S') { qi += L; }
                else if (op=='H' || op=='N' || op=='P') { }
            }
        }
        free(qseq); free(tseq);
    }
    if (qrep < 0) qrep = 0; if (trep < 0) trep = 0;
    printf("direction\tpaf_records\tused_records\tskipped_records\traw_matched\tquery_repeat_excluded\ttarget_repeat_excluded\trepeat_excluded\tunique_matched\tgap_query\tgap_target\tambiguous\tcallable\tquery_gc\ttarget_gc\tmismatches\tgc_changing\tgc_conserving\tcore_callable\tcore_query_gc\tcore_target_gc\tcore_mismatches\tcore_gc_changing\tcore_gc_conserving\trepeat_paf_records\tcigar_eq_columns\tcigar_x_columns\tmasked_x20_columns\tmasked_x20_runs\n");
    printf("%s\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\n",
        direction, records, used_records, skipped,
        (long)st.raw_matched, (long)st.q_repeat_excluded, (long)st.t_repeat_excluded, (long)st.repeat_excluded,
        (long)st.unique_matched, (long)st.gap_q, (long)st.gap_t, (long)st.ambiguous,
        (long)st.callable, (long)st.qgc, (long)st.tgc, (long)st.mismatches, (long)st.gcchg, (long)st.gccons,
        (long)st.core_callable, (long)st.core_qgc, (long)st.core_tgc, (long)st.core_mm, (long)st.core_gcchg, (long)st.core_gccons,
        repeat_records, (long)st.cigar_eq_columns, (long)st.cigar_x_columns,
        (long)st.masked_x20_columns, (long)st.masked_x20_runs);
    free(line.s); bgzf_close(fp); fai_destroy(qfai); fai_destroy(tfai);
    return 0;
}
