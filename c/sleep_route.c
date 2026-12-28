/* After deduplication the two "sleep-route" labels are one network function. This measures, for the
   7,360 model-robust two-habit profiles, which DISTINCT variant blocks each single sleep habit once
   that function is set aside -- i.e. why excluding it rescues only part of the profile space. */
#include "mci_core.h"
#define MAXP 1100
static int vj[MAXV],vv[MAXV],vc[MAXV];
static unsigned char nomok[MAXP][S/2]; static unsigned short vf[MAXP][S/2];
static unsigned char okv[NO+1][MAXV][S/2]; static int s1[NO+1],ns1=0,s1opt[NO+1];
static int psub[MAXP],pcnt[MAXP],np=0;
int main(void){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){ int dep=0;
   for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs){vj[nv]=j;vv[nv]=v;vc[nv]=c;nv++;} } }
 { int nlab=nv,w=1;
   for(int v=1;v<nlab;v++){ int dup=0;
     for(int k=1;k<w&&!dup;k++){ int same=1; for(int st=0;st<S&&same;st++) if(Fv[v][st]!=Fv[k][st]) same=0; if(same) dup=1; }
     if(dup) continue; if(w!=v){for(int st=0;st<S;st++)Fv[w][st]=Fv[v][st];vj[w]=vj[v];vv[w]=vv[v];vc[w]=vc[v];} w++; }
   nv=w; }
 int crit=-1, sleepv=-1;
 for(int v=1;v<nv;v++){ if(!strcmp(nm[vj[v]],"mci")&&!strcmp(nm[vv[v]],"wsq3")&&vc[v]==0) crit=v;
   if(!strcmp(nm[vj[v]],"mci")&&(!strcmp(nm[vv[v]],"sleeplivroom")||!strcmp(nm[vv[v]],"waso"))&&vc[v]==1) sleepv=v; }
 printf("distinct variants: %d; critical walking index %d; sleep-route index %d (%s<-%s@%d)\n",
        nv-1,crit,sleepv,nm[vj[sleepv]],nm[vv[sleepv]],vc[sleepv]);
 for(int sub=0;sub<(1<<NO);sub++){ if(__builtin_popcount(sub)>4) continue;
   int mask=0,val=0,ok=1,cnt=0,which=-1;
   for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++; which=k; }
   if(!ok) continue; int p=np++; psub[p]=sub; pcnt[p]=cnt; int slot=-1;
   if(cnt<=1){ slot=ns1; s1[ns1]=p; s1opt[ns1]=which; ns1++; }
   for(int v=0;v<nv;v++){ classify_sync(Fv[v],mask,val);
     for(int x=1;x<S;x+=2){ int r=res[(x&~mask)|val]; if(v==0) nomok[p][x>>1]=r; else { if(!r) vf[p][x>>1]++; if(slot>=0) okv[slot][v][x>>1]=r; } } } }
 long blockers[MAXV]={0}; long need2=0, rescued=0;
 for(int i=0;i<S/2;i++){
   int one=0,any=0;
   for(int p=0;p<np;p++){ if(nomok[p][i]&&vf[p][i]==0){ any=1; if(pcnt[p]<=1) one=1; } }
   if(!any||one) continue; need2++;
   int ok_wo=0;
   for(int t=0;t<ns1;t++){ int p=s1[t]; if(!nomok[p][i]) continue; int bad=0;
     for(int v=1;v<nv&&!bad;v++) if(v!=sleepv&&!okv[t][v][i]) bad=1;
     if(!bad){ok_wo=1;break;} }
   if(ok_wo){ rescued++; continue; }
   /* not rescued: for each single habit that is viable nominally, record its blocking variants (excl. sleepv) */
   int seen[MAXV]={0};
   for(int t=0;t<ns1;t++){ int p=s1[t]; if(!nomok[p][i]||pcnt[p]==0) continue;
     for(int v=1;v<nv;v++) if(v!=sleepv&&!okv[t][v][i]) seen[v]=1; }
   for(int v=1;v<nv;v++) if(seen[v]) blockers[v]++; }
 printf("two-habit profiles: %ld; rescued by setting aside the sleep-route network: %ld; still blocked: %ld\n\n",
        need2,rescued,need2-rescued);
 printf("among the still-blocked profiles, variants that block at least one otherwise-viable single habit:\n");
 for(int v=1;v<nv;v++) if(blockers[v]>(need2-rescued)/2)
   printf("  %-12s <- %-12s @%d : blocks for %ld profiles%s\n",nm[vj[v]],nm[vv[v]],vc[v],blockers[v], v==crit?"   <-- critical walking error":"");
 return 0; }
