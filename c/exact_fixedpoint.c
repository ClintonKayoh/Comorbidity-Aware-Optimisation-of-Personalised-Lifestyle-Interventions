/* Exact model-robust optimum with a FIXED-POINT goal (used to validate the robust MILP).
   For every MCI-on patient x0: the minimum baseline cost of a plan (up to 4 habits, healthy direction only)
   such that, in the nominal network AND in all 70 single-edge-removal variants, the synchronous
   trajectory from x0 ends in a fixed point with MCI off. Writes ../results/robust_fixedpoint_opt.txt
   ("state_code cost", 1e+09 = no plan with up to 4 habits works) and prints a summary. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 15
#define S (1<<N)
#define B(s,i) (((s)>>(i))&1)
enum {MCI,NUMTRANS,NUMFIR,OOH,WSQ3,MEANWS,NUMWALKS,WSCV,TTIB,WSSIGMA,TIMEASLEEP,SLEEPLIV,WASO,COMPUSE,SLAT};
const char*nm[N]={"mci","numtrans","numfir","oohhours","wsq3","meanws","numwalks","wscv","ttib","wssigma","timeasleep","sleeplivroom","waso","compuse","sleeplatency"};
static int F0(int s){
 int mci=B(s,0),numtrans=B(s,1),numfir=B(s,2),wsq3=B(s,4),meanws=B(s,5),numwalks=B(s,6),wscv=B(s,7),
     ttib=B(s,8),wssigma=B(s,9),timeasleep=B(s,10),sleepliv=B(s,11),waso=B(s,12),compuse=B(s,13),slat=B(s,14);
 int f[N];
 f[0]=!wsq3&&!compuse&&((!waso&&sleepliv)||waso);
 f[1]=numfir;
 f[2]=(!numtrans&&((!sleepliv&&!wsq3)||sleepliv))||numtrans;
 f[3]=!ttib&&((!sleepliv&&((numfir&&numwalks)||!numfir))||sleepliv);
 f[4]=(!meanws&&!numwalks&&!mci)||meanws;
 f[5]=wsq3&&((wscv&&wssigma)||!wscv);
 f[6]=wssigma&&!wscv;
 f[7]=wssigma&&(!meanws||(meanws&&mci));
 f[8]=timeasleep; f[9]=wscv&&meanws; f[10]=ttib; f[11]=timeasleep&&!ttib;
 f[12]=slat&&ttib; f[13]=!mci&&wssigma; f[14]=waso&&ttib;
 int r=0; for(int i=0;i<N;i++) r|=f[i]<<i; return r;
}
typedef struct{int node,val;double base,mA,mI;} Opt;
Opt opts[]={
 {NUMTRANS,1,1,3,1},{OOH,1,2,2,1},{NUMWALKS,1,2,3,1},{MEANWS,1,3,3,1},{WSQ3,1,3,3,1},
 {WSCV,0,3,2,1},{WSSIGMA,0,3,2,1},{SLEEPLIV,0,1,1,3},
 {TTIB,0,2,1,3},{TTIB,1,1,1,3},{TIMEASLEEP,1,2,1,3},{WASO,0,2,1,3},{SLAT,0,2,1,3}};
#define NO ((int)(sizeof(opts)/sizeof(opts[0])))
#define MAXV 200
static int Fv[MAXV][S]; int nv=0;      /* variant 0 = original */
static int nxt[S]; static signed char res[S],st[S]; static int stk[S+5];
static void classify_sync(const int*F,int mask,int val){
 memset(res,-1,S); memset(st,0,S);
 for(int s0=0;s0<S;s0++){ if(res[s0]>=0) continue;
  int n=0,s=s0; while(res[s]<0&&st[s]==0){st[s]=1;stk[n++]=s;s=(F[s]&~mask)|val;}
  int r; if(res[s]>=0) r=res[s]; else { int t=(F[s]&~mask)|val; r=(t==s)&&!B(s,0); }
  for(int k=0;k<n;k++){res[stk[k]]=r;st[stk[k]]=2;}
 }
}
/* asynchronous: good[s]=1 iff every terminal SCC reachable from s has MCI off everywhere */
static int idx[S],low[S],comp[S],cstk[S],cs,callst[S],calledge[S]; static char onst[S],bad_c[S]; static int ncomp;
static unsigned char good[S];
static void classify_async(int mask,int val){
 const int*F=Fv[0];
 for(int s=0;s<S;s++){idx[s]=-1;onst[s]=0;}
 int counter=0; ncomp=0; cs=0;
 for(int r=0;r<S;r++){ if(idx[r]>=0) continue;
  int sp=0; callst[sp]=r; calledge[sp]=0; idx[r]=low[r]=counter++; cstk[cs++]=r; onst[r]=1;
  while(sp>=0){
   int v=callst[sp]; int fp=(F[v]&~mask)|val; int diff=fp^v; int e=calledge[sp];
   int pushed=0;
   while(e<N){ int j=e++; if(!(diff>>j&1)) continue; int w=v^(1<<j);
     if(idx[w]<0){ calledge[sp]=e; sp++; callst[sp]=w; calledge[sp]=0; idx[w]=low[w]=counter++; cstk[cs++]=w; onst[w]=1; pushed=1; break; }
     else if(onst[w]&&idx[w]<low[v]) low[v]=idx[w]; }
   if(pushed) continue;
   calledge[sp]=e;
   if(low[v]==idx[v]){ /* pop SCC; successors' SCCs already finished */
     int c=ncomp++; int terminal=1,hasmci=0,succbad=0; int start=cs;
     do{ start--; }while(cstk[start]!=v);
     for(int k=start;k<cs;k++){int u=cstk[k]; onst[u]=0; comp[u]=c;}
     for(int k=start;k<cs;k++){int u=cstk[k]; if(B(u,0)) hasmci=1;
       int d=((F[u]&~mask)|val)^u; for(int j=0;j<N;j++) if(d>>j&1){int w=u^(1<<j); if(comp[w]!=c){terminal=0; if(bad_c[comp[w]]) succbad=1;}}}
     bad_c[c]= terminal? hasmci : succbad;
     for(int k=start;k<cs;k++) good[cstk[k]]=!bad_c[c];
     cs=start;
   }
   sp--; if(sp>=0){int p=callst[sp]; if(low[v]<low[p]) low[p]=low[v];}
  }
 }
}
#define NCRIT 4
const char*cn[NCRIT]={"NOMINAL (synchronous)","TIMING-ROBUST (asynchronous)","MODEL-ROBUST (all edge variants)","MODEL-ROBUST (>=90% of variants)"};

int main(){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs) nv++; } }
 static double best[S]; for(int s=0;s<S;s++) best[s]=1e9;
 static unsigned char ok[S];
 for(int sub=0;sub<(1<<NO);sub++){
  if(__builtin_popcount(sub)>4) continue;
  int mask=0,val=0,good_=1; double c=0;
  for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){good_=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; c+=opts[k].base; }
  if(!good_) continue;
  for(int x=0;x<S;x++) ok[x]=1;
  for(int v=0;v<nv;v++){ classify_sync(Fv[v],mask,val); for(int x=0;x<S;x++) ok[x]&=res[(x&~mask)|val]; }
  for(int x=1;x<S;x+=2) if(ok[x]&&c<best[x]) best[x]=c;
 }
 FILE*f=fopen("../results/robust_fixedpoint_opt.txt","w"); for(int x=1;x<S;x+=2) fprintf(f,"%d %g\n",x,best[x]); fclose(f);
 int hist[20]={0},none=0; double tot=0; int n=0;
 for(int x=1;x<S;x+=2){ if(best[x]>1e8){none++;continue;} hist[(int)best[x]]++; tot+=best[x]; n++; }
 printf("variants: %d\nMCI-on patients: %d; with a working plan: %d; none within 4 habits: %d\nmean minimum cost (patients with a plan): %.3f\ncost distribution:",nv-1,S/2,n,none,tot/n);
 for(int c=0;c<20;c++) if(hist[c]) printf(" %d:%d",c,hist[c]); printf("\n");
}
