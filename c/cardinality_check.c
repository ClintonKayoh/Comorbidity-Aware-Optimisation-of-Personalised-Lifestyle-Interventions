/* Referee point: the tables say "profiles needing k habits", but the optimisation minimises COST.
   For each MCI-positive profile and each criterion, compare
     (a) the minimum feasible cardinality  h(x0)  = fewest habits in ANY feasible plan, and
     (b) the cardinality of the cost-optimal plan (ties broken by fewest habits).
   If (b) > (a) for some profile, "needing k habits" overstates what is mathematically necessary. */
#include "mci_core.h"
#define MAXP 1100
static unsigned char W[2][MAXP][S/2];
static int psub[MAXP],pcnt[MAXP],np=0; static double pc[MAXP];
int main(void){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs) nv++; } }
 static unsigned char all[S];
 for(int sub=0;sub<(1<<NO);sub++){ if(__builtin_popcount(sub)>4) continue;
  int mask=0,val=0,ok=1,cnt=0; double c=0;
  for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++; c+=opts[k].base; }
  if(!ok) continue; int p=np++; psub[p]=sub; pcnt[p]=cnt; pc[p]=c;
  for(int v=0;v<nv;v++){ classify_sync(Fv[v],mask,val);
    if(v==0){ for(int x=0;x<S;x++) all[x]=res[(x&~mask)|val]; for(int x=1;x<S;x+=2) W[0][p][x>>1]=res[(x&~mask)|val]; }
    else for(int x=0;x<S;x++) all[x]&=res[(x&~mask)|val]; }
  for(int x=1;x<S;x+=2) W[1][p][x>>1]=all[x]; }
 const char*cn[2]={"Nominal","Model-robust"};
 for(int c=0;c<2;c++){
   long diff=0, tot=0; int worst=0; long hist[5]={0};
   for(int i=0;i<S/2;i++){
     int hmin=99; double best=1e9; int bcnt=99;
     for(int p=0;p<np;p++) if(W[c][p][i]){
        if(pcnt[p]<hmin) hmin=pcnt[p];
        if(pc[p]<best-1e-9 || (pc[p]<best+1e-9 && pcnt[p]<bcnt)){ best=pc[p]; bcnt=pcnt[p]; } }
     if(hmin==99) continue; tot++;
     if(bcnt>hmin){ diff++; if(bcnt-hmin>worst) worst=bcnt-hmin; hist[bcnt]++; }
   }
   printf("%-13s: profiles where the cost-optimal plan uses MORE habits than the minimum feasible: %ld of %ld",cn[c],diff,tot);
   if(diff) printf(" (largest excess %d; by cost-optimal cardinality:",worst), printf(" 1:%ld 2:%ld 3:%ld 4:%ld)",hist[1],hist[2],hist[3],hist[4]);
   printf("\n");
 }
 return 0; }
