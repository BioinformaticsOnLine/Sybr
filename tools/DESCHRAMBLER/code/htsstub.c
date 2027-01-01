/* Stand-ins for the four htslib functions that kent's linefile.c references.
 * They are reached only when kent reads a tabix-indexed file, which
 * inferAdjProb never does (it reads plain-text genome files), so linking
 * these instead of htslib keeps inferAdjProb free of an htslib runtime
 * dependency. If one is ever called it stops with a clear message. */
#include <stdio.h>
#include <stdlib.h>
#include "htslib/hts.h"
#include "htslib/tbx.h"

static void no_tabix(const char *fn)
{
    fprintf(stderr, "inferAdjProb: %s() called, but this build has no tabix/htslib support\n", fn);
    exit(255);
}

int hts_close(htsFile *fp) { (void)fp; no_tabix("hts_close"); return -1; }
void hts_itr_destroy(hts_itr_t *iter) { (void)iter; no_tabix("hts_itr_destroy"); }
void tbx_destroy(tbx_t *tbx) { (void)tbx; no_tabix("tbx_destroy"); }
int tbx_itr_next1(htsFile *htsfp, tbx_t *tbx, hts_itr_t *iter, void *r)
{
    (void)htsfp; (void)tbx; (void)iter; (void)r;
    no_tabix("tbx_itr_next1");
    return -1;
}
