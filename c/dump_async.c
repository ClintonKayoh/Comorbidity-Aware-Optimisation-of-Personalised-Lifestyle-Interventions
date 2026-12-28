/* Writes the asynchronous classification (1 = every reachable attractor has MCI off) for every state,
   with no plan and with ttib held at 0, so python/check_async.py can compare state by state. */
#include "mci_core.h"
static int F[S];
int main(void){
 for(int s=0;s<S;s++) F[s]=F0(s);
 struct {const char*file;int mask,val;} runs[2]={{"../results/async_noplan.txt",0,0},{"../results/async_ttib0.txt",1<<TTIB,0}};
 for(int r=0;r<2;r++){ classify_async(F,runs[r].mask,runs[r].val);
  FILE*f=fopen(runs[r].file,"w"); for(int s=0;s<S;s++){ int s0=(s&~runs[r].mask)|runs[r].val; fprintf(f,"%d %d\n",s,good[s0]); } fclose(f);
  int c=0,m=0; for(int s=0;s<S;s++) if(B(s,0)){m++; c+=good[(s&~runs[r].mask)|runs[r].val];}
  printf("%s: %d of %d MCI-on patients cured (%.1f%%)\n",runs[r].file,c,m,100.0*c/m); }
 return 0; }
