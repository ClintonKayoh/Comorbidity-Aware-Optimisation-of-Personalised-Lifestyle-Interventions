/* Sensitivity to the set of allowed interventions (synchronous criteria, baseline costs, no comorbidity).
   Intervention sets: all 13 options; no time-in-bed options; sleep options only; walking/activity options only.
   For each set: share of MCI-positive profiles that can reach an MCI-free attractor with up to 4 habits, mean
   minimum cost among those, and the number of habits, under the nominal and model-robust criteria. */
#include "mci_core.h"
#define MAXP 1100
static unsigned char Wn[MAXP][S/2],Wm[MAXP][S/2];
static int psub[MAXP],pcnt[MAXP],np=0; static double pc[MAXP];
static int is_sleep(int k){ int j=opts[k].node; return j==SLEEPLIV||j==TTIB||j==TIMEASLEEP||j==WASO||j==SLAT; }
static int is_tib(int k){ return opts[k].node==TTIB; }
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
    if(v==0) for(int x=0;x<S;x++) all[x]=res[(x&~mask)|val]; else for(int x=0;x<S;x++) all[x]&=res[(x&~mask)|val];
    if(v==0) for(int x=1;x<S;x+=2) Wn[p][x>>1]=res[(x&~mask)|val]; }
  for(int x=1;x<S;x+=2) Wm[p][x>>1]=all[x]; }
 static unsigned char reach[4][S/2]; /* model-robust reachability per set */
 const char*setname[4]={"all 13 options","no time-in-bed options","sleep options only","walking/activity options only"};
 for(int set=0;set<4;set++){
  int allowed=0; for(int k=0;k<NO;k++){ int a = set==0 ? 1 : set==1 ? !is_tib(k) : set==2 ? is_sleep(k) : !is_sleep(k); if(a) allowed|=1<<k; }
  for(int crit=0;crit<2;crit++){ unsigned char (*W)[S/2] = crit? Wm:Wn;
   long cur=0; double sum=0; int h[5]={0};
   for(int i=0;i<S/2;i++){ double b=1e9; int bp=-1;
     for(int p=0;p<np;p++) if((psub[p]&~allowed)==0 && W[p][i] && (pc[p]<b-1e-9||(pc[p]<b+1e-9&&pcnt[p]<pcnt[bp]))){b=pc[p];bp=p;}
     if(bp>=0){cur++; sum+=b; h[pcnt[bp]]++; if(crit) reach[set][i]=1;} }
   printf("%-30s %-12s reachable %6ld of %d (%.1f%%)  mean cost %.4f  habits 0/1/2/3/4 %d/%d/%d/%d/%d\n",setname[set],crit?"model-robust":"nominal",
     cur,S/2,100.0*cur/(S/2),cur?sum/cur:0.0,h[0],h[1],h[2],h[3],h[4]); } }
 { int neither=0; for(int i=0;i<S/2;i++) if(!reach[2][i]&&!reach[3][i]) neither++;
   printf("model-robust: profiles that neither sleep-only nor walking/activity-only plans can serve: %d of %d (%.1f%%)\n",neither,S/2,100.0*neither/(S/2)); }
 return 0; }
