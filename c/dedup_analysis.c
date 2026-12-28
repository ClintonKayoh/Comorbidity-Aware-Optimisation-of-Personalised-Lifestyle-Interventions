/* Referee Correction 2: the 70 labelled single stuck-at scenarios do not induce 70 distinct network
   functions. This program deduplicates the family by comparing the full next-state maps, then repeats
   the two analyses whose outcome can depend on how often an equivalent model is counted:
     (a) the tolerance sweep (how many FAILING scenarios may be permitted), and
     (b) the leave-one-out criticality analysis.
   Strict robustness is unaffected by duplicates, and that is reported as a check. */
#include "mci_core.h"
#define MAXP 1100
static int keep[MAXV], nkeep=0;
static int vj[MAXV], vi[MAXV], vc[MAXV];
static unsigned char Wn[MAXP][S/2];
static unsigned short nfail[MAXP][S/2];
static unsigned char okv[NO+1][MAXV][S/2];   /* single-habit plans only: all the leave-one-out needs */
static int s1plan[NO+1], ns1=0;
static int psub[MAXP],pcnt[MAXP],np=0; static double pc[MAXP];

int main(void){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs){ vj[nv]=j; vi[nv]=v; vc[nv]=c; nv++; } } }
 printf("labelled scenarios (including nominal): %d\n", nv);
 /* deduplicate by full next-state map */
 for(int v=1;v<nv;v++){
   int dup=-1;
   for(int k=0;k<nkeep && dup<0;k++){ int same=1;
     for(int s=0;s<S && same;s++) if(Fv[v][s]!=Fv[keep[k]][s]) same=0;
     if(same) dup=keep[k]; }
   if(dup<0) keep[nkeep++]=v;
   else printf("  %s<-%s@%d induces the same network as %s<-%s@%d\n",
               nm[vj[v]],nm[vi[v]],vc[v], nm[vj[dup]],nm[vi[dup]],vc[dup]);
 }
 printf("distinct non-nominal network functions: %d (family of %d including nominal)\n\n", nkeep, nkeep+1);

 /* enumerate plans once; record success in nominal and in each KEPT variant */
 for(int sub=0;sub<(1<<NO);sub++){ if(__builtin_popcount(sub)>4) continue;
   int mask=0,val=0,ok=1,cnt=0; double c=0;
   for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++; c+=opts[k].base; }
   if(!ok) continue; int p=np++; psub[p]=sub; pcnt[p]=cnt; pc[p]=c;
   classify_sync(Fv[0],mask,val); for(int x=1;x<S;x+=2) Wn[p][x>>1]=res[(x&~mask)|val];
   int slot=-1; if(cnt<=1){ slot=ns1; s1plan[ns1++]=p; }
   for(int k=0;k<nkeep;k++){ classify_sync(Fv[keep[k]],mask,val);
     for(int x=1;x<S;x+=2){ int r=res[(x&~mask)|val]; if(slot>=0) okv[slot][k][x>>1]=r; if(!r) nfail[p][x>>1]++; } } }

 /* (0) strict model robustness: must be identical to the labelled family */
 { double sum=0; long h[5]={0};
   for(int i=0;i<S/2;i++){ double b=1e9; int bp=-1;
     for(int p=0;p<np;p++) if(Wn[p][i]&&nfail[p][i]==0&&(pc[p]<b-1e-9||(pc[p]<b+1e-9&&pcnt[p]<pcnt[bp]))){b=pc[p];bp=p;}
     sum+=b; h[pcnt[bp]]++; }
   printf("strict model-robust on the DEDUPLICATED family: mean cost %.4f, habits 0/1/2 = %ld/%ld/%ld\n",
          sum/(S/2),h[0],h[1],h[2]);
   printf("  (labelled family gave mean 2.8240, habits 2016/7008/7360)\n\n"); }

 /* (a) tolerance sweep over DISTINCT functions */
 printf("tolerance sweep, permitted failing DISTINCT networks k (baseline costs, no comorbidity):\n");
 printf("%4s %12s %22s\n","k","mean cost","two-habit profiles");
 int tols[]={0,1,2,3,4,5,7,10,14,20,55};
 for(unsigned t=0;t<sizeof tols/sizeof tols[0];t++){ int tol=tols[t]; double sum=0; long h2=0;
   for(int i=0;i<S/2;i++){ double b=1e9; int bp=-1;
     for(int p=0;p<np;p++) if(Wn[p][i]&&nfail[p][i]<=tol&&(pc[p]<b-1e-9||(pc[p]<b+1e-9&&pcnt[p]<pcnt[bp]))){b=pc[p];bp=p;}
     sum+=b; if(pcnt[bp]>=2) h2++; }
   printf("%4d %12.4f %22ld\n",tol,sum/(S/2),h2); }

 /* (b) leave-one-out criticality over DISTINCT functions */
 printf("\nleave-one-out on the deduplicated family (model-robust two-habit profiles):\n");
 long need2=0; for(int i=0;i<S/2;i++){ int one=0;
   for(int p=0;p<np&&!one;p++) if(pcnt[p]<=1&&Wn[p][i]&&nfail[p][i]==0) one=1;
   int any=0; for(int p=0;p<np&&!any;p++) if(Wn[p][i]&&nfail[p][i]==0) any=1;
   if(any&&!one) need2++; }
 printf("  profiles with no single-habit robust plan: %ld\n", need2);
 for(int k=0;k<nkeep;k++){ long rescued=0;
   for(int i=0;i<S/2;i++){
     int one=0; for(int p=0;p<np&&!one;p++) if(pcnt[p]<=1&&Wn[p][i]&&nfail[p][i]==0) one=1;
     if(one) continue;
     int any=0; for(int p=0;p<np&&!any;p++) if(Wn[p][i]&&nfail[p][i]==0) any=1;
     if(!any) continue;
     int one2=0;
     for(int t=0;t<ns1&&!one2;t++){ int p=s1plan[t]; if(!Wn[p][i]) continue;
       int bad=0; for(int q=0;q<nkeep&&!bad;q++) if(q!=k&&!okv[t][q][i]) bad=1;
       if(!bad) one2=1; }
     if(one2) rescued++; }
   if(rescued) printf("  excluding %s<-%s@%d rescues %ld profiles\n", nm[vj[keep[k]]],nm[vi[keep[k]]],vc[keep[k]],rescued); }
 return 0; }
