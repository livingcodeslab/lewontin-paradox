#!/usr/bin/env python3
"""Print an instrumented translation unit. Never edits the source tree."""
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
def insert(a,b):
    global s
    if s.count(a)!=1: raise SystemExit("Unexpected vc_count_tract.c version at "+a)
    s=s.replace(a,b)
insert('/* Walk one chunk', '#include "phase_probe.h"\n/* Walk one chunk')
insert('const char *paf_path = argv[1];','pinit();\n    const char *paf_path = argv[1];')
insert('c->masked_runs++;','pend(); c->masked_runs++;')
insert('if (idx < 0) continue;', 'if (idx < 0) { pend(); continue; }')
insert('c->nsites++;','px(qb,tb,c->cs[c->nsites]); c->nsites++;')
insert("if (op == '=')       { c->matches += n; qi += n;", """if(op=='=') pequal(qseq+qi,tseq_ext+t_off+ti,n,t_base+ti,core_mask,core_nwin,core_window);
            else pend();
            if (op == '=')       { c->matches += n; qi += n;""")
insert('free(toks);','pend(); free(toks);')
insert('/* final flush */','pout();\n    /* final flush */')
print(s)
