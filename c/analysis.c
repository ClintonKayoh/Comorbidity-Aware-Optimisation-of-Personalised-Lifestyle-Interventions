#include "mci_core.h"
/* criteria (nested): 0 nominal = sync; 1 timing-robust = sync AND async; 2 model-robust = sync in all 71 networks;
   3 combined = sync AND async in all 71 networks. Hence 3 => 1 => 0 and 3 => 2 => 0 for every plan and patient. */
#define NC 4
#define MAXP 1100
const char*cn[NC]={"Nominal","Timing-robust","Model-robust","Combined (timing + model)"};
static unsigned char W[NC][MAXP][S/2];     /* works for MCI-on patient x (index x>>1) */
static int pmask[MAXP],pval[MAXP],pcnt[MAXP],psub[MAXP]; int np=0;
static unsigned char le1_sync[MAXV][S/2],le1_async[MAXV][S/2]; /* some plan with <=1 habit works in variant v alone */
static int vj[MAXV],vv[MAXV],vc[MAXV];
static unsigned char okS[S],okA[S],allS[S],allA[S];
static double cost_of(int p,const double*base,const double*mA,const double*mI,int g){
 double c=0; for(int k=0;k<NO;k++) if(psub[p]>>k&1){ double m=1; if(g&1) m*=mA[k]; if(g&2) m*=mI[k]; c+=base[k]*m; } return c; }
/* optimal plan per patient for a cost vector; returns mean cost, fills opt[] */
static double solve(int crit,int g,const double*base,const double*mA,const double*mI,int*opt,double*univ,int*univp){
 static double pc[MAXP]; for(int p=0;p<np;p++) pc[p]=cost_of(p,base,mA,mI,g);
 double sum=0; long cnt=0; *univ=1e9; *univp=-1;
 for(int i=0;i<S/2;i++){ double b=1e9; int bp=-1;
   for(int p=0;p<np;p++) if(W[crit][p][i] && (pc[p]<b-1e-9 || (pc[p]<b+1e-9 && bp>=0 && pcnt[p]<pcnt[bp]))){b=pc[p];bp=p;}
   opt[i]=bp; if(bp>=0){sum+=b;cnt++;} }
 for(int p=0;p<np;p++){ int all=1; for(int i=0;i<S/2&&all;i++) if(!W[crit][p][i]) all=0; if(all&&pc[p]<*univ){*univ=pc[p];*univp=p;} }
 return cnt? sum/cnt : -1;
}
static void planname(int p,char*buf){ buf[0]=0; if(pcnt[p]==0){strcpy(buf,"(nothing)");return;}
 for(int k=0;k<NO;k++) if(psub[p]>>k&1){ char t[64]; sprintf(t,"%s%s=%d",buf[0]?" + ":"",nm[opts[k].node],opts[k].val); strcat(buf,t);} }
int main(){
 for(int s=0;s<S;s++) Fv[0][s]=F0(s); nv=1;
 for(int j=0;j<N;j++) for(int v=0;v<N;v++){
   int dep=0; for(int s=0;s<S&&!dep;s++) if(B(F0(s),j)!=B(F0(s^(1<<v)),j)) dep=1; if(!dep) continue;
   for(int c=0;c<2;c++){ int differs=0;
     for(int s=0;s<S;s++){int sv=c?(s|1<<v):(s&~(1<<v)); int b=B(F0(sv),j); Fv[nv][s]=(Fv[0][s]&~(1<<j))|(b<<j); if(b!=B(Fv[0][s],j)) differs=1;}
     if(differs){vj[nv]=j;vv[nv]=v;vc[nv]=c;nv++;} } }
 /* enumerate plans and evaluate all criteria */
 for(int sub=0;sub<(1<<NO);sub++){
  if(__builtin_popcount(sub)>4) continue;
  int mask=0,val=0,ok=1,cnt=0;
  for(int k=0;k<NO;k++) if(sub>>k&1){ if(mask>>opts[k].node&1){ok=0;break;} mask|=1<<opts[k].node; val|=opts[k].val<<opts[k].node; cnt++; }
  if(!ok) continue; int p=np++; pmask[p]=mask; pval[p]=val; pcnt[p]=cnt; psub[p]=sub;
  for(int v=0;v<nv;v++){
    classify_sync(Fv[v],mask,val);  for(int x=0;x<S;x++) okS[x]=res[(x&~mask)|val];
    classify_async(Fv[v],mask,val); for(int x=0;x<S;x++) okA[x]=good[(x&~mask)|val];
    if(v==0){ for(int x=0;x<S;x++){allS[x]=okS[x];allA[x]=okA[x];}
              for(int x=1;x<S;x+=2){W[0][p][x>>1]=okS[x];W[1][p][x>>1]=okS[x]&&okA[x];} }
    else for(int x=0;x<S;x++){allS[x]&=okS[x];allA[x]&=okA[x];}
    if(cnt<=1) for(int x=1;x<S;x+=2){ if(okS[x]) le1_sync[v][x>>1]=1; if(okS[x]&&okA[x]) le1_async[v][x>>1]=1; }
  }
  for(int x=1;x<S;x+=2){W[2][p][x>>1]=allS[x]; W[3][p][x>>1]=allS[x]&&allA[x];}
 }
 printf("plans: %d   variants: %d   patients (MCI on): %d\n",np,nv-1,S/2);
 double base[NO],mA[NO],mI[NO]; for(int k=0;k<NO;k++){base[k]=opts[k].base;mA[k]=opts[k].mA;mI[k]=opts[k].mI;}
 static int opt0[NC][4][S/2]; double nom_mean[4]={0}; const char*gn[4]={"none","arthritis","insomnia","both"};
 /* ---------- Part 1: all criteria incl. combined ---------- */
 printf("\n=== PART 1: optimal plans under each requirement (baseline costs) ===\n");
 for(int c=0;c<NC;c++){
  printf("\n-- %s --\n",cn[c]);
  double m0=0;
  for(int g=0;g<4;g++){ double u; int up; double m=solve(c,g,base,mA,mI,opt0[c][g],&u,&up); if(g==0) m0=m; if(c==0) nom_mean[g]=m;
   int hist[6]={0}; long cur=0; int *seen=calloc(MAXP,sizeof(int)); int distinct=0;
   for(int i=0;i<S/2;i++) if(opt0[c][g][i]>=0){cur++; hist[pcnt[opt0[c][g][i]]]++; if(!seen[opt0[c][g][i]]++) distinct++;}
   char nb[256]=""; if(up>=0) planname(up,nb);
   printf("[%-9s] curable %5.1f%%  mean cost %5.2f [exact %.4f, price of robustness %.4f] (cost of comorbidity %+.2f)  habits 0/1/2/3/4: %d/%d/%d/%d/%d  distinct plans %d\n",
     gn[g],100.0*cur/(S/2),m,m,m-nom_mean[g],m-m0,hist[0],hist[1],hist[2],hist[3],hist[4],distinct);
   if(up>=0) printf("             universal plan (cost %.0f, value of personalisation %.2f): %s\n",u,u-m,nb);
   else printf("             no universal plan with <=4 habits\n");
   if(g==0||g==3){ /* top plans */
     int *ct=calloc(MAXP,sizeof(int)); for(int i=0;i<S/2;i++) if(opt0[c][g][i]>=0) ct[opt0[c][g][i]]++;
     printf("             most common optimal plans:");
     for(int r=0;r<4;r++){int bk=-1; for(int p=0;p<np;p++) if(ct[p]>0&&(bk<0||ct[p]>ct[bk])) bk=p; if(bk<0)break; char b2[256]; planname(bk,b2); printf(" [%s] %.0f%%;",b2,100.0*ct[bk]/cur); ct[bk]=0;}
     printf("\n"); free(ct);
     printf("             share of patients whose optimal plan contains each habit:");
     for(int k=0;k<NO;k++){ long h=0; for(int i=0;i<S/2;i++) if(opt0[c][g][i]>=0 && (psub[opt0[c][g][i]]>>k&1)) h++;
       if(h) printf(" %s=%d %.2f%%;",nm[opts[k].node],opts[k].val,100.0*h/cur); }
     printf("\n"); }
   free(seen); } }
 /* ---------- Nesting check: a stricter criterion never gives a cheaper plan ---------- */
 { int pairs[4][2]={{1,0},{2,0},{3,1},{3,2}}; printf("\n=== Nesting check (patients whose optimal cost under the stricter criterion is LOWER) ===\n");
   for(int q=0;q<4;q++){ int a=pairs[q][0],b=pairs[q][1];
     for(int g=0;g<4;g++){ double ca=0,cb=0; int viol=0; static double pc2[MAXP];
       for(int p=0;p<np;p++) pc2[p]=cost_of(p,base,mA,mI,g);
       for(int i=0;i<S/2;i++){ ca=pc2[opt0[a][g][i]]; cb=pc2[opt0[b][g][i]]; if(ca<cb-1e-9) viol++; }
       printf("  %s vs %s [%s]: %d\n",cn[a],cn[b],gn[g],viol); } } }
 /* ---------- Ties: how much of the plan statistics depends on the tie-break ----------
    Tie-break used everywhere: among cheapest plans, fewest habits; then the first plan in enumeration order
    (options in the order of the opts[] table). Here we look at ALL cheapest plans (baseline costs, no comorbidity). */
 { printf("\n=== Ties among cheapest plans (baseline costs, no comorbidity) ===\n");
   int walkk[NO]; for(int k=0;k<NO;k++){ int j=opts[k].node; walkk[k]=!(j==SLEEPLIV||j==TTIB||j==TIMEASLEEP||j==WASO||j==SLAT); }
   int meanws_k=-1; for(int k=0;k<NO;k++) if(opts[k].node==MEANWS) meanws_k=k;
   static double pcb[MAXP]; for(int p=0;p<np;p++) pcb[p]=cost_of(p,base,mA,mI,0);
   for(int c=0;c<NC;c++){ long multi=0,walk_every=0,walk_some=0,mw_every=0,mw_some=0,two=0,two_struct=0; static char used[MAXP]; memset(used,0,sizeof used);
     for(int i=0;i<S/2;i++){ double b=1e9; for(int p=0;p<np;p++) if(W[c][p][i]&&pcb[p]<b) b=pcb[p];
       int nopt=0,we=1,ws=0,me=1,ms=0,st=1;
       for(int p=0;p<np;p++) if(W[c][p][i]&&pcb[p]<b+1e-9){ nopt++; used[p]=1;
         int hw=0,hs=0; for(int k=0;k<NO;k++) if(psub[p]>>k&1){ if(walkk[k]) hw++; else hs++; }
         if(hw) ws=1; else we=0; if(psub[p]>>meanws_k&1) ms=1; else me=0; if(!(hw==1&&hs==1)) st=0; }
       if(nopt>1) multi++; walk_every+=we; walk_some+=ws; mw_every+=me; mw_some+=ms;
       if(pcnt[opt0[c][0][i]]==2){ two++; two_struct+=st; } }
     int distinct=0; for(int p=0;p<np;p++) distinct+=used[p];
     printf("%-26s profiles with >1 cheapest plan: %ld (%.1f%%); walking/activity habit in every cheapest plan: %.1f%%, in some: %.1f%%; meanws=1 in every: %.1f%%, in some: %.1f%%; plans cheapest for at least one profile: %d; two-habit profiles whose every cheapest plan has one walking/activity and one sleep habit: %ld of %ld\n",
       cn[c],multi,100.0*multi/(S/2),100.0*walk_every/(S/2),100.0*walk_some/(S/2),100.0*mw_every/(S/2),100.0*mw_some/(S/2),distinct,two_struct,two); } }
 /* ---------- Part 2: critical links ---------- */
 printf("\n=== PART 2: critical links (variants in which some patients need 2+ habits) ===\n");
 printf("%-48s %12s %12s\n","link stuck (rule <- input fixed to value)","sync: #pts","sync+async: #pts");
 for(int v=1;v<nv;v++){ int ns=0,na=0; for(int i=0;i<S/2;i++){ if(!le1_sync[v][i]) ns++; if(!le1_async[v][i]) na++; }
   if(ns||na){ char lab[96]; sprintf(lab,"%s <- %s fixed at %d",nm[vj[v]],nm[vv[v]],vc[v]); printf("%-48s %12d %12d\n",lab,ns,na);} }
 { int ns=0,na=0; for(int i=0;i<S/2;i++){ if(!le1_sync[0][i]) ns++; if(!le1_async[0][i]) na++; } printf("%-48s %12d %12d\n","(original network)",ns,na); }
 /* ---------- Part 3: cost sensitivity ---------- */
 printf("\n=== PART 3: cost sensitivity ===\n");
 /* scenario A: sleep restriction (time in bed down) NOT harder under insomnia */
 { double mI2[NO]; memcpy(mI2,mI,sizeof mI2); for(int k=0;k<NO;k++) if(opts[k].node==TTIB&&opts[k].val==0) mI2[k]=1;
   printf("\nScenario A: insomnia does not make 'less time in bed' harder (sleep restriction is an insomnia therapy)\n");
   for(int c=0;c<NC;c++){ printf("  %-26s cost of comorbidity A/I/both:",cn[c]); double m0=0; static int tmp[S/2];
     for(int g=0;g<4;g++){double u;int up; double m=solve(c,g,base,mA,mI2,tmp,&u,&up); if(g==0) m0=m; else printf(" %+.2f",m-m0);} printf("\n"); } }
 /* scenario B: random costs, 40 draws: base in [1,3], affected multipliers in [1.5,4] */
 /* 40 random cost vectors, shared by all criteria. They are read from ../results/random_costs.csv if that
    file exists (so results are identical on every platform); otherwise they are drawn with rand() seeded
    with 7 and written to that file. Columns: draw, option, base, arthritis multiplier, insomnia multiplier. */
 int R=40; static double RB[40][NO],RA[40][NO],RI[40][NO];
 { FILE*rc=fopen("../results/random_costs.csv","r");
   if(rc){ char line[256]; if(!fgets(line,sizeof line,rc)) return 1;
     for(int r=0;r<R;r++) for(int k=0;k<NO;k++){ int rr,kk; char nmb[32]; if(fscanf(rc," %d,%d,%31[^,],%lf,%lf,%lf",&rr,&kk,nmb,&RB[r][k],&RA[r][k],&RI[r][k])!=6) return 1; }
     fclose(rc); printf("\n(random cost vectors read from results/random_costs.csv)\n"); }
   else { srand(7); rc=fopen("../results/random_costs.csv","w"); fprintf(rc,"draw,option_index,option,base,arthritis_multiplier,insomnia_multiplier\n");
     for(int r=0;r<R;r++) for(int k=0;k<NO;k++){ RB[r][k]=1+2.0*rand()/RAND_MAX; RA[r][k]=mA[k]>1? 1.5+2.5*rand()/RAND_MAX : 1; RI[r][k]=mI[k]>1? 1.5+2.5*rand()/RAND_MAX : 1;
       fprintf(rc,"%d,%d,%s%s,%.10f,%.10f,%.10f\n",r,k,nm[opts[k].node],opts[k].val?"_up":"_down",RB[r][k],RA[r][k],RI[r][k]); }
     fclose(rc); printf("\n(random cost vectors drawn with seed 7 and written to results/random_costs.csv)\n"); } }
 for(int c=0;c<NC;c++){
  double sumcoc[4]={0},mincoc[4],maxcoc[4]; for(int g=0;g<4;g++){mincoc[g]=1e9;maxcoc[g]=-1e9;}
  double stab[4]={0}; static int tmp[4][S/2];
  for(int r=0;r<R;r++){
   const double *b2=RB[r],*a2=RA[r],*i2=RI[r];
   double m[4]; for(int g=0;g<4;g++){double u;int up; m[g]=solve(c,g,b2,a2,i2,tmp[g],&u,&up);}
   for(int g=0;g<4;g++){ double coc=m[g]-m[0]; sumcoc[g]+=coc; if(coc<mincoc[g])mincoc[g]=coc; if(coc>maxcoc[g])maxcoc[g]=coc;
     /* stable = the random-cost optimal plan is also a cheapest plan under baseline costs (tie-independent) */
     long same=0,tot=0; for(int i=0;i<S/2;i++) if(opt0[c][g][i]>=0){tot++;
       if(cost_of(tmp[g][i],base,mA,mI,g) < cost_of(opt0[c][g][i],base,mA,mI,g)+1e-9) same++;} stab[g]+=(double)same/tot; }
  }
  printf("\n%s, %d random cost draws:\n",cn[c],R);
  for(int g=0;g<4;g++) printf("  [%-9s] cost of comorbidity mean %+.2f (range %+.2f to %+.2f); profiles whose plan is also cheapest at baseline costs: %.0f%%\n",
     gn[g],sumcoc[g]/R,mincoc[g],maxcoc[g],100*stab[g]/R);
 }
}
