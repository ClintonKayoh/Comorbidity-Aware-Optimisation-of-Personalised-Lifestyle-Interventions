/* Longest transient into a fixed point: over all plans (up to 4 habits), all 71 networks (original +
   70 edge-removal variants) and all start states whose synchronous trajectory ends in a fixed point,
   the largest number of steps t until x(t) is that fixed point. A MILP horizon T >= this value makes
   the time-expanded formulation exact for the fixed-point goal. */
#include "mci_core.h"
int main(void){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs) nv++; } }
 static int len[S]; int worst=0, worst_nominal=0, worst_noplan=0;
 for(int sub=0;sub<(1<<NO);sub++){
  if(__builtin_popcount(sub)>4) continue;
  int mask=0,val=0,ok=1;
  for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; }
  if(!ok) continue;
  for(int v=0;v<nv;v++){ const int*F=Fv[v];
   for(int s=0;s<S;s++) len[s]=-2;                 /* -2 unknown, -1 ends in a cycle */
   for(int s0=0;s0<S;s0++){ if((s0&mask)!=val) continue;   /* pinned start states only */
     int path[64],n=0,s=s0;
     while(len[s]==-2 && n<64){ int t=(F[s]&~mask)|val; if(t==s){len[s]=0;break;} path[n++]=s; s=t; }
     int base = len[s]==-2 ? -1 : len[s];
     for(int k=n-1;k>=0;k--){ base = base<0 ? -1 : base+1; len[path[k]]=base; }
     if(len[s0]>worst) worst=len[s0]; if(v==0&&len[s0]>worst_nominal) worst_nominal=len[s0]; if(v==0&&sub==0&&len[s0]>worst_noplan) worst_noplan=len[s0]; }
  } }
 printf("longest transient into a fixed point over all plans and all 71 networks: %d steps\n",worst);
 printf("over all plans, original network only: %d steps\n",worst_nominal);
 printf("original network with no plan: %d steps\n",worst_noplan);
 return 0; }
