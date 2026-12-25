/* Exploratory run that ALSO allows "computer use" (compuse) as an intervention. compuse enters the MCI rule
   directly (MCI = !wsq3 & !compuse & ...), so holding it on switches MCI off for every patient at cost 1.
   This is why the main analyses exclude compuse: it is a marker of cognition, not a lever. */
/* Option 1 model on Dinwoodie (2016) network: per-patient min-cost persistent pinning,
   comorbidity groups: none, arthritis (A), insomnia (I), both. Synchronous dynamics. */
#include <stdio.h>
#include <string.h>
#define N 15
#define S (1<<N)
enum {MCI,NUMTRANS,NUMFIR,OOH,WSQ3,MEANWS,NUMWALKS,WSCV,TTIB,WSSIGMA,TIMEASLEEP,SLEEPLIV,WASO,COMPUSE,SLAT};
const char*nm[N]={"mci","numtrans","numfir","oohhours","wsq3","meanws","numwalks","wscv","ttib","wssigma","timeasleep","sleeplivroom","waso","compuse","sleeplatency"};
#define B(s,i) (((s)>>(i))&1)
static int F(int s){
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
 f[8]=timeasleep;
 f[9]=wscv&&meanws;
 f[10]=ttib;
 f[11]=timeasleep&&!ttib;
 f[12]=slat&&ttib;
 f[13]=!mci&&wssigma;
 f[14]=waso&&ttib;
 int r=0; for(int i=0;i<N;i++) r|=f[i]<<i; return r;
}
/* intervention options: node, value held, base cost, arthritis multiplier, insomnia multiplier */
typedef struct{int node,val;double base,mA,mI;} Opt;
Opt opts[]={
 {NUMTRANS,1,1,3,1},{OOH,1,2,2,1},{NUMWALKS,1,2,3,1},{MEANWS,1,3,3,1},{WSQ3,1,3,3,1},
 {WSCV,0,3,2,1},{WSSIGMA,0,3,2,1},{COMPUSE,1,1,1,1},{SLEEPLIV,0,1,1,1},
 {TTIB,0,2,1,1},{TTIB,1,1,1,3},{TIMEASLEEP,1,2,1,3},{WASO,0,2,1,3},{SLAT,0,2,1,3}};
#define NO (sizeof(opts)/sizeof(opts[0]))
static int nxt[S]; static signed char res[S]; /* 1 = ends in MCI-off attractor, 0 = not */
static int stk[S+5];
static void classify(int mask,int val){
 for(int s=0;s<S;s++) nxt[s]=(F(s)&~mask)|val;
 memset(res,-1,S); static signed char st[S]; memset(st,0,S);
 for(int s0=0;s0<S;s0++){ if(res[s0]>=0) continue;
  int n=0,s=s0; while(res[s]<0&&st[s]==0){st[s]=1;stk[n++]=s;s=nxt[s];}
  int r;
  if(res[s]>=0) r=res[s];
  else { /* s on new cycle */ r=1; int t=s; do{ if(B(t,0)) r=0; t=nxt[t];}while(t!=s); }
  for(int k=0;k<n;k++){res[stk[k]]=r;st[stk[k]]=2;}
 }
}
int main(){
 /* enumerate all subsets of options, skipping those that pin the same node twice */
 static double best[4][S]; static int bestsub[4][S],bestcnt[4][S];
 for(int g=0;g<4;g++) for(int s=0;s<S;s++){best[g][s]=1e9;bestsub[g][s]=-1;}
 double univ[4]={1e9,1e9,1e9,1e9}; int univsub[4]={-1,-1,-1,-1};
 int nsub=0;
 for(int sub=0;sub<(1<<NO);sub++){
  int mask=0,val=0,ok=1,cnt=0; double c[4]={0,0,0,0};
  for(int k=0;k<(int)NO;k++) if(sub>>k&1){
   if(mask>>opts[k].node&1){ok=0;break;}
   mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++;
   c[0]+=opts[k].base; c[1]+=opts[k].base*opts[k].mA; c[2]+=opts[k].base*opts[k].mI; c[3]+=opts[k].base*opts[k].mA*opts[k].mI;
  }
  if(!ok) continue; nsub++;
  classify(mask,val);
  int allcured=1;
  for(int x=0;x<S;x++){ if(!B(x,0)) continue;           /* patients currently with MCI on */
   int cured=res[(x&~mask)|val];
   if(!cured){allcured=0;continue;}
   for(int g=0;g<4;g++) if(c[g]<best[g][x]-1e-9||(c[g]<best[g][x]+1e-9&&cnt<bestcnt[g][x])){best[g][x]=c[g];bestsub[g][x]=sub;bestcnt[g][x]=cnt;}
  }
  if(allcured) for(int g=0;g<4;g++) if(c[g]<univ[g]){univ[g]=c[g];univsub[g]=sub;}
 }
 const char*gn[4]={"no comorbidity","arthritis","insomnia","arthritis+insomnia"};
 printf("interventions enumerated: %d; patients (MCI on): %d\n",nsub,S/2);
 double base_mean=0;
 for(int g=0;g<4;g++){
  long cur=0; double sum=0,sumc=0; int freq[NO]; memset(freq,0,sizeof freq); int hist[8]={0};
  for(int x=0;x<S;x++){ if(!B(x,0)) continue; if(bestsub[g][x]<0) continue; cur++; sum+=best[g][x]; sumc+=bestcnt[g][x];
   hist[bestcnt[g][x]<7?bestcnt[g][x]:7]++;
   for(int k=0;k<(int)NO;k++) if(bestsub[g][x]>>k&1) freq[k]++; }
  double mean=sum/cur; if(g==0) base_mean=mean;
  printf("\n[%s] curable: %.1f%%  mean min cost %.2f  mean #habits %.2f  (extra cost vs none: %+.2f)\n",gn[g],100.0*cur/(S/2),mean,sumc/cur,mean-base_mean);
  printf("  #habits in optimal plan: "); for(int h=0;h<8;h++) if(hist[h]) printf("%d:%d ",h,hist[h]); printf("\n");
  printf("  universal plan cost %.1f -> value of personalisation %.2f; universal plan:",univ[g],univ[g]-mean);
  for(int k=0;k<(int)NO;k++) if(univsub[g]>>k&1) printf(" %s=%d",nm[opts[k].node],opts[k].val); printf("\n");
  printf("  habits used most in optimal plans:");
  for(int r=0;r<5;r++){int bk=-1;for(int k=0;k<(int)NO;k++) if(bk<0||freq[k]>freq[bk]) bk=k; if(freq[bk]==0)break; printf(" %s=%d(%.0f%%)",nm[opts[bk].node],opts[bk].val,100.0*freq[bk]/cur); freq[bk]=-1;}
  printf("\n");
 }
}
