/* Robustness to TWO simultaneous errors. The family U2 contains the original network, the 70 single
   stuck-at variants and every network in which two different edges are stuck at constants (4 constant
   combinations per pair of edges). For every plan (up to 4 habits) and MCI-positive profile we count the
   networks of U2 in which the synchronous dynamics fail to reach an MCI-free attractor. Reports:
   (a) the strict criterion "success in all of U2";
   (b) for each profile, the fewest failing networks any plan can achieve, and the cost of the cheapest
       plan achieving it (baseline costs);
   (c) the pairs of errors under which no plan works for any profile, and why. */
#include "mci_core.h"
#define MAXP 1100
static unsigned short nfail[MAXP][S/2];
static int pmask[MAXP],pval[MAXP],pcnt[MAXP],psub[MAXP],np=0;
static int E_j[64],E_i[64],ne=0;
static int F[S];
static void build(int k,const int*oj,const int*oi,const int*oc){
 for(int s=0;s<S;s++){ int r=F0(s);
   for(int a=0;a<k;a++){ if(a>0&&oj[a]==oj[0]) continue;      /* same rule handled together below */
     int sv=s; for(int b=0;b<k;b++) if(oj[b]==oj[a]) sv=oc[b]?(sv|1<<oi[b]):(sv&~(1<<oi[b]));
     r=(r&~(1<<oj[a]))|(B(F0(sv),oj[a])<<oj[a]); }
   F[s]=r; } }
int main(void){
 for(int j=0;j<N;j++) for(int i=0;i<N;i++){ int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<i)),j)) dep=1; if(dep){E_j[ne]=j;E_i[ne]=i;ne++;} }
 for(int sub=0;sub<(1<<NO);sub++){ if(__builtin_popcount(sub)>4) continue;
  int mask=0,val=0,ok=1,cnt=0;
  for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++; }
  if(!ok) continue; pmask[np]=mask; pval[np]=val; pcnt[np]=cnt; psub[np]=sub; np++; }
 long nnet=0; int impossible=0;
 FILE*imp=fopen("../results/two_errors_impossible_pairs.txt","w");
 /* enumerate networks: 0 errors, 1 error, 2 errors */
 for(int e1=-1;e1<ne;e1++) for(int e2=e1;e2<ne;e2++){
   int k; int oj[2],oi[2]; 
   if(e1<0&&e2<0) continue;
   if(e1<0){ k=1; oj[0]=E_j[e2]; oi[0]=E_i[e2]; } else { if(e2==e1) continue; k=2; oj[0]=E_j[e1]; oi[0]=E_i[e1]; oj[1]=E_j[e2]; oi[1]=E_i[e2]; }
   for(int cc=0;cc<(1<<k);cc++){ int oc[2]={cc&1,(cc>>1)&1};
     build(k,oj,oi,oc); nnet++;
     long anyok=0;
     for(int p=0;p<np;p++){ classify_sync(F,pmask[p],pval[p]);
       for(int x=1;x<S;x+=2){ int r=res[(x&~pmask[p])|pval[p]]; if(!r) nfail[p][x>>1]++; else anyok++; } }
     if(anyok==0){ impossible++; fprintf(imp,"%s<-%s@%d",nm[oj[0]],nm[oi[0]],oc[0]); if(k==2) fprintf(imp," & %s<-%s@%d",nm[oj[1]],nm[oi[1]],oc[1]); fprintf(imp,"\n"); }
   } }
 /* original network */
 for(int s=0;s<S;s++) F[s]=F0(s); nnet++;
 for(int p=0;p<np;p++){ classify_sync(F,pmask[p],pval[p]); for(int x=1;x<S;x+=2) if(!res[(x&~pmask[p])|pval[p]]) nfail[p][x>>1]++; }
 fclose(imp);
 printf("networks in U2: %ld (1 original + %d single + %ld double)\n",nnet,2*ne,nnet-1-2*ne);
 printf("networks in which no plan works for any profile: %d (listed in results/two_errors_impossible_pairs.txt)\n",impossible);
 const char*gn[4]={"none","arthritis","insomnia","both"};
 for(int g=0;g<4;g++){ double pc[MAXP]; for(int p=0;p<np;p++){ double c=0; for(int k=0;k<NO;k++) if(psub[p]>>k&1){ double m=1; if(g&1) m*=opts[k].mA; if(g&2) m*=opts[k].mI; c+=opts[k].base*m;} pc[p]=c; }
   long strict=0; double sumfail=0, sumcost=0; int h[5]={0}; 
   for(int i=0;i<S/2;i++){ int bestf=1<<30; for(int p=0;p<np;p++) if(nfail[p][i]<bestf) bestf=nfail[p][i];
     if(bestf==0) strict++;
     double b=1e9; int bp=-1; for(int p=0;p<np;p++) if(nfail[p][i]==bestf&&(pc[p]<b-1e-9||(pc[p]<b+1e-9&&pcnt[p]<pcnt[bp]))){b=pc[p];bp=p;}
     sumfail+=bestf; sumcost+=b; h[pcnt[bp]]++; }
   printf("[%-9s] profiles curable in ALL of U2: %ld of %d; most robust plan per profile: mean failing networks %.2f of %ld (%.2f%%), mean cost of cheapest most-robust plan %.4f, habits 0/1/2/3/4 %d/%d/%d/%d/%d\n",
     gn[g],strict,S/2,sumfail/(S/2),nnet,100.0*sumfail/(S/2)/nnet,sumcost/(S/2),h[0],h[1],h[2],h[3],h[4]); }
 /* distribution of the minimum number of failing networks */
 { int mx=0; static int bestf_i[S/2]; for(int i=0;i<S/2;i++){ int bf=1<<30; for(int p=0;p<np;p++) if(nfail[p][i]<bf) bf=nfail[p][i]; bestf_i[i]=bf; if(bf>mx) mx=bf; }
   int lo=1<<30; for(int i=0;i<S/2;i++) if(bestf_i[i]<lo) lo=bestf_i[i];
   printf("minimum number of failing networks per profile: min %d, max %d; distribution:",lo,mx);
   for(int v=lo;v<=mx;v++){ int c=0; for(int i=0;i<S/2;i++) if(bestf_i[i]==v) c++; if(c) printf(" %d:%d",v,c); } printf("\n"); }
 return 0; }
