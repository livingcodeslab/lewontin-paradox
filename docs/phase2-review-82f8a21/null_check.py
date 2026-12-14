"""Run from the repo root before or after the patch. Requires Python and cc.
This drives the actual C probe in memory, with no alignment files.
The labels are independent fair coins. A valid comparison centers on zero excess.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import os,subprocess
prelude = r"""
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
static int bidx(char b){return 0;}
static char up(char b){return toupper(b);}
"""
test = r"""
int main(void) {
    pinit();
    uint64_t arng=34;
    for (int z=0;z<30000;z++) {
        for (int i=0;i<20;i++) {
            plen=2500+i*10;
            int gc=next64(&arng)%2;
            px(gc?'G':'A',gc?'A':'G',1,"mock",plen);
        }
        plen+=2500;
        pend();
    }
    Block *b=blocks[block_key("mock",2500)&65535];
    for(int h=0;h<=1;h++) {
        MStat *s=h? &b->nullst[2].m[0] : &b->obs[2].m[0];
        printf("%s n=%ld signOpp %.6f linearOpp %.6f signB2 %.6f linB2 %.6f\n",
               h?"null":"input",s->n_complete,(double)s->bw_pos/s->n_complete,
               (double)s->blw_pos/s->lin_all_n, s->sumB2/s->n_complete,
               s->lin_all_sumB2/s->lin_all_n);
    }
    return 0;
}
"""
src = Path('analysis/phase2/phase_probe2.h').read_text()
with TemporaryDirectory() as tmp:
    c=Path(tmp)/'mock.c'
    p=Path(tmp)/'mock'
    c.write_text(prelude+src+test)
    subprocess.run(['cc','-O3',str(c),'-o',str(p),'-lm'],check=True)
    env=dict(os.environ,PHASE_REPS='16',PHASE_SEED='19',PHASE_NULL_BLOCK='20',PHASE_EDGE_BP='0',PHASE_BLOCK_SIZE='5000000')
    subprocess.run([str(p)],env=env,check=True)

