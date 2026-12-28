/* DEDUPLICATED tolerance sweep (referee Correction 2).
   Identical to tolerance_sweep.c except that the variant family is first reduced to its DISTINCT
   network functions, so that a tolerance of k permits k failing NETWORKS rather than k failing labels.
   Strict robustness (k=0) is unchanged by this; the tolerated-failure curve is not.
   Original header follows.
   Tolerance sweep for the model-robust criterion, and the character of the variant family.
   A plan "works with tolerance k" for a patient if it succeeds (synchronous, MCI-free attractor) in the
   original network and fails in at most k of the 70 stuck-at variants. k = 0 is the model-robust criterion.
   Also reports, for the empty plan, how many variants cure more / fewer patients than the original network. */
#include "mci_core.h"
#define MAXP 1100
static unsigned char nomok[MAXP][S/2], vfail[MAXP][S/2];
static int psub[MAXP],pcnt[MAXP],np=0;
static int vj[MAXV],vv[MAXV],vc[MAXV];
int main(void){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs){vj[nv]=j;vv[nv]=v;vc[nv]=c;nv++;} } }
 /* --- deduplicate: keep one representative per distinct next-state map --- */
 { int nlab=nv, w=1;
   for(int v=1;v<nlab;v++){ int dup=0;
     for(int k=1;k<w && !dup;k++){ int same=1;
       for(int st=0;st<S && same;st++) if(Fv[v][st]!=Fv[k][st]) same=0;
       if(same) dup=1; }
     if(dup) continue;
     if(w!=v){ for(int st=0;st<S;st++) Fv[w][st]=Fv[v][st]; vj[w]=vj[v]; vv[w]=vv[v]; vc[w]=vc[v]; }
     w++; }
   printf("labelled stuck-at scenarios: %d; distinct network functions: %d\n", nlab-1, w-1);
   nv=w; }
 /* character of the variants (empty plan) */
 classify_sync(Fv[0],0,0); int base=0; for(int x=1;x<S;x+=2) base+=res[x];
 int more=0,fewer=0,same=0,allcured=0;
 for(int v=1;v<nv;v++){ classify_sync(Fv[v],0,0); int c=0; for(int x=1;x<S;x+=2) c+=res[x];
   if(c>base) more++; else if(c<base) fewer++; else same++; if(c==S/2){ allcured++; printf("  variant curing every patient with no plan: %s <- %s stuck at %d\n",nm[vj[v]],nm[vv[v]],vc[v]); } }
 printf("variants: %d; with no plan the original network cures %d of %d MCI-positive profiles\n",nv-1,base,S/2);
 printf("variants curing more profiles with no plan: %d; fewer: %d; the same number: %d; all profiles: %d\n\n",more,fewer,same,allcured);
 for(int sub=0;sub<(1<<NO);sub++){
  if(__builtin_popcount(sub)>4) continue;
  int mask=0,val=0,ok=1,cnt=0;
  for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++; }
  if(!ok) continue; int p=np++; psub[p]=sub; pcnt[p]=cnt;
  for(int v=0;v<nv;v++){ classify_sync(Fv[v],mask,val);
    for(int x=1;x<S;x+=2){ int r=res[(x&~mask)|val]; if(v==0) nomok[p][x>>1]=r; else if(!r) vfail[p][x>>1]++; } }
 }
 const char*gn[4]={"none","arthritis","insomnia","both"};
 static double pc[4][MAXP];
 for(int g=0;g<4;g++) for(int p=0;p<np;p++){ double c=0; for(int k=0;k<NO;k++) if(psub[p]>>k&1){ double m=1; if(g&1) m*=opts[k].mA; if(g&2) m*=opts[k].mI; c+=opts[k].base*m; } pc[g][p]=c; }
 int tols[]={0,1,2,3,4,5,7,10,14,21,35,55}; int nt=sizeof tols/sizeof tols[0];
 double nommean[4]={0};
 printf("%-10s %-9s %10s %8s %18s\n","tolerance","profile","mean cost","PoR","habits 0/1/2/3/4");
 for(int t=-1;t<nt;t++){ int tol= t<0? 1000 : tols[t];   /* t=-1: nominal (variants ignored) */
  for(int g=0;g<4;g++){ double sum=0; int h[5]={0};
   for(int i=0;i<S/2;i++){ double b=1e9; int bp=-1;
     for(int p=0;p<np;p++) if(nomok[p][i]&&vfail[p][i]<=tol&&(pc[g][p]<b-1e-9||(pc[g][p]<b+1e-9&&pcnt[p]<pcnt[bp]))){b=pc[g][p];bp=p;}
     sum+=b; h[pcnt[bp]]++; }
   double m=sum/(S/2); if(t<0) nommean[g]=m;
   char lab[16]; if(t<0) sprintf(lab,"nominal"); else sprintf(lab,"%d",tol);
   printf("%-10s %-9s %10.4f %8.4f %6d/%d/%d/%d/%d\n",lab,gn[g],m,m-nommean[g],h[0],h[1],h[2],h[3],h[4]); } }
 return 0; }
