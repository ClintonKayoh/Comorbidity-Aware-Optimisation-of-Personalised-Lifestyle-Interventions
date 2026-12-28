#include "mci_core.h"
/* Leave-one-variant-out. For single-habit plans only: works per variant. A link v is "critical" for patient x if
   no single habit works in all variants, but some single habit works in all variants except v. */
static unsigned char WS[NO+1][MAXV][S/2], WA[NO+1][MAXV][S/2];
static int vj[MAXV],vv[MAXV],vc[MAXV];
int main(){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs){vj[nv]=j;vv[nv]=v;vc[nv]=c;nv++;} } }
 /* --- referee Correction 2: reduce the family to its DISTINCT network functions before the
    leave-one-out, so that excluding a scenario excludes the network and not merely one label --- */
 { int nlab=nv,w=1;
   for(int v=1;v<nlab;v++){ int dup=0;
     for(int k=1;k<w&&!dup;k++){ int same=1; for(int st=0;st<S&&same;st++) if(Fv[v][st]!=Fv[k][st]) same=0; if(same) dup=1; }
     if(dup) continue; if(w!=v){for(int st=0;st<S;st++)Fv[w][st]=Fv[v][st];vj[w]=vj[v];vv[w]=vv[v];vc[w]=vc[v];} w++; }
   printf("labelled scenarios %d -> distinct network functions %d\n", nlab-1, w-1); nv=w; }
 /* plan 0 = nothing, plans 1..NO = single option */
 for(int p=0;p<=NO;p++){ int mask=0,val=0; if(p>0){mask=1<<opts[p-1].node; val=opts[p-1].val<<opts[p-1].node;}
   for(int v=0;v<nv;v++){ classify_sync(Fv[v],mask,val); classify_async(Fv[v],mask,val);
     for(int x=1;x<S;x+=2){ WS[p][v][x>>1]=res[(x&~mask)|val]; WA[p][v][x>>1]=good[(x&~mask)|val]&&res[(x&~mask)|val]; } } }
 for(int mode=0;mode<2;mode++){
  unsigned char (*W)[MAXV][S/2]= mode? WA:WS;   /* WA holds sync AND async (combined criterion) */
  int crit[MAXV]={0}; long need2=0;
  for(int i=0;i<S/2;i++){
    int single_ok=0; for(int p=0;p<=NO&&!single_ok;p++){int all=1; for(int v=0;v<nv&&all;v++) if(!W[p][v][i]) all=0; if(all) single_ok=1;}
    if(single_ok) continue; need2++;
    for(int d=1;d<nv;d++){ int rescued=0;
      for(int p=0;p<=NO&&!rescued;p++){int all=1; for(int v=0;v<nv&&all;v++) if(v!=d&&!W[p][v][i]) all=0; if(all) rescued=1;}
      if(rescued) crit[d]++; } }
  printf("\n%s [DEDUPLICATED]: %ld patients need 2+ habits. Links whose correctness alone decides it (patients rescued to 1 habit if that link is trusted):\n",
     mode?"Combined (sync and async, all networks)":"Model-robust",need2);
  for(int r=0;r<8;r++){int bk=-1; for(int d=1;d<nv;d++) if(crit[d]>0&&(bk<0||crit[d]>crit[bk])) bk=d; if(bk<0)break;
    printf("   %-14s rule, input %-13s fixed at %d : %6d patients (%.0f%%)\n",nm[vj[bk]],nm[vv[bk]],vc[bk],crit[bk],100.0*crit[bk]/need2); crit[bk]=0;}
 }

 /* Mechanism: for the model-robust two-habit profiles, in which variants does each single habit fail? */
 printf("\nMechanism (model-robust, synchronous). For profiles needing 2 habits: for each single habit, the variants in which it fails\n");
 printf("(counted over those profiles; a habit 'works except in v' if it fails ONLY in variant v)\n");
 for(int p=1;p<=NO;p++){
   long only_crit=0, fails_crit=0, prof=0; int failhist[MAXV]={0};
   for(int i=0;i<S/2;i++){
     int single_ok=0; for(int q=0;q<=NO&&!single_ok;q++){int all=1; for(int v=0;v<nv&&all;v++) if(!WS[q][v][i]) all=0; if(all) single_ok=1;}
     if(single_ok) continue; prof++;
     int nf=0,last=-1; for(int v=0;v<nv;v++) if(!WS[p][v][i]){nf++; last=v; failhist[v]++;}
     if(nf==1 && vj[last]==MCI && vv[last]==WSQ3 && vc[last]==0) only_crit++;
   }
   int crit=-1; for(int v=1;v<nv;v++) if(vj[v]==MCI&&vv[v]==WSQ3&&vc[v]==0) crit=v;
   fails_crit=failhist[crit];
   printf("  %-14s=%d: fails only in the critical variant for %ld of %ld profiles; fails in the critical variant for %ld; fails in the original network for %d; variants where it fails most often:",
     nm[opts[p-1].node],opts[p-1].val,only_crit,prof,fails_crit,failhist[0]);
   for(int r=0;r<3;r++){int bk=-1; for(int v=1;v<nv;v++) if(v!=crit&&failhist[v]>0&&(bk<0||failhist[v]>failhist[bk])) bk=v; if(bk<0)break;
     printf(" [%s<-%s@%d: %d]",nm[vj[bk]],nm[vv[bk]],vc[bk],failhist[bk]); failhist[bk]=0;}
   printf("\n");
 }
}
