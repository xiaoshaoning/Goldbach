/* Compute S_2 over F_{7^3} for d=5, D=2, Q=t^5.
   GF(7^3) = F7[x]/(x^3 + x^2 + 1).  Fast C extension probe. */
#include <stdio.h>
#include <string.h>
#include <omp.h>
#define P 5
#define N 4
#define Q 625
static int dig[Q][N], mul_t[Q][Q], add_t[Q][Q], neg_t[Q], inv_t[Q];

static int raw_mul(int a, int b) {
    int tmp[2*N-1];
    memset(tmp, 0, sizeof(tmp));
    for (int i=0;i<N;i++) for (int j=0;j<N;j++)
        tmp[i+j] = (tmp[i+j] + dig[a][i]*dig[b][j]) % P;
    int mod[5] = {1,0,1,1,1}; /* x^4+x^3+x^2+1 mod 5 */
    for (int deg=2*N-2; deg>=N; deg--) {
        int c = tmp[deg] % P;
        if (c) for (int k=0;k<=N;k++)
            tmp[deg-N+k] = (tmp[deg-N+k] - c*mod[k]) % P;
    }
    int val=0;
    for (int i=N-1;i>=0;i--) val = val*P + ((tmp[i]%P)+P)%P;
    return val;
}
static void init_field(void) {
    for (int idx=0; idx<Q; idx++) {
        int x=idx;
        for (int i=0;i<N;i++) { dig[idx][i]=x%P; x/=P; }
    }
    for (int a=0;a<Q;a++) for (int b=0;b<Q;b++) {
        int s=0;
        for (int i=N-1;i>=0;i--) s = s*P + (dig[a][i]+dig[b][i])%P;
        add_t[a][b]=s;
        mul_t[a][b]=raw_mul(a,b);
    }
    for (int a=0;a<Q;a++) {
        int v=0;
        for (int i=N-1;i>=0;i--) v = v*P + (P-dig[a][i])%P;
        neg_t[a]=v;
    }
    inv_t[0]=0;
    for (int a=1;a<Q;a++) {
        int res=1, base=a, e=Q-2;
        while (e) {
            if (e&1) res=mul_t[res][base];
            base=mul_t[base][base];
            e>>=1;
        }
        inv_t[a]=res;
    }
}
static int plen(int *a) { int l=10; while (l>1 && a[l-1]==0) l--; return l; }
static void trim(int *a) { while (a[5]==0) { for(int i=0;i<5;i++) a[i]=a[i+1]; a[5]=0; } }
/* fixed degree arrays size 10 for simplicity */
static void Ptrim(int *a) {
    int l=10;
    while (l>1 && a[l-1]==0) l--;
    for (int i=l;i<10;i++) a[i]=0;
}
static void Padd(int *a, int *b, int *out) {
    for (int i=0;i<10;i++) out[i]=add_t[a[i]][b[i]];
    Ptrim(out);
}
static void Psub(int *a, int *b, int *out) {
    for (int i=0;i<10;i++) out[i]=add_t[a[i]][neg_t[b[i]]];
    Ptrim(out);
}
static void Pmulmod(int *a, int *b, int *f, int *out) {
    int tmp[20]; memset(tmp,0,sizeof(tmp));
    for (int i=0;i<10;i++) if (a[i]) for (int j=0;j<10;j++) if (b[j])
        tmp[i+j]=add_t[tmp[i+j]][mul_t[a[i]][b[j]]];
    int degf=plen(f)-1; int invlead=inv_t[f[degf]];
    for (int d=19; d>=degf; d--) {
        if (tmp[d]) {
            int c=mul_t[tmp[d]][invlead];
            for (int k=0;k<=degf;k++)
                tmp[d-degf+k]=add_t[tmp[d-degf+k]][neg_t[mul_t[c][f[k]]]];
        }
    }
    for (int i=0;i<10;i++) out[i]=(i<10?tmp[i]:0);
    Ptrim(out);
}
static void Ppowmod(int *base, int exp, int *f, int *out) {
    int res[10], b[10], tmp[10];
    memset(res,0,sizeof(res)); res[0]=1;
    memcpy(b,base,sizeof(b));
    while (exp) {
        if (exp&1) { Pmulmod(res,b,f,tmp); memcpy(res,tmp,sizeof(res)); }
        Pmulmod(b,b,f,tmp); memcpy(b,tmp,sizeof(b));
        exp>>=1;
    }
    memcpy(out,res,sizeof(res));
}
static void Pdivmod(int *a, int *b, int *q, int *r) {
    int aa[10], bb[10];
    memcpy(aa,a,sizeof(aa)); memcpy(bb,b,sizeof(bb));
    memset(q,0,10*sizeof(int));
    int lena=plen(aa), lenb=plen(bb);
    int invlead=inv_t[bb[lenb-1]];
    while (lena>=lenb && (lena>1 || aa[0]!=0)) {
        int d=lena-lenb;
        int c=mul_t[aa[lena-1]][invlead];
        q[d]=add_t[q[d]][c];
        for (int k=0;k<lenb;k++)
            aa[d+k]=add_t[aa[d+k]][neg_t[mul_t[c][bb[k]]]];
        memset(r,0,10*sizeof(int));
        for (int i=0;i<10;i++) r[i]=aa[i];
        Ptrim(r);
        for (int i=0;i<10;i++) aa[i]=r[i];
        lena=plen(aa);
    }
    memcpy(r,aa,sizeof(aa));
    Ptrim(q); Ptrim(r);
}
static void Pgcd(int *a, int *b, int *g) {
    int aa[10],bb[10],r[10],q[10],tmp[10];
    memcpy(aa,a,sizeof(aa)); memcpy(bb,b,sizeof(bb));
    while (plen(bb)>1 || bb[0]!=0) {
        Pdivmod(aa,bb,q,r);
        memcpy(aa,bb,sizeof(aa)); memcpy(bb,r,sizeof(bb));
    }
    int invlead=inv_t[aa[plen(aa)-1]];
    for (int i=0;i<10;i++) tmp[i]=mul_t[aa[i]][invlead];
    memcpy(g,tmp,sizeof(tmp)); Ptrim(g);
}
static int mobius6(int *f) {
    int ff[10]; memcpy(ff,f,sizeof(ff)); Ptrim(ff);
    int deg=plen(ff)-1; if (deg<=0) return 0;
    int der[10]; memset(der,0,sizeof(der));
    for (int i=1;i<=deg;i++) {
        int c=i%P; if (!c) der[i-1]=0; else {
            int val=0;
            for (int j=N-1;j>=0;j--) val=val*P+(c*dig[ff[i]][j])%P;
            der[i-1]=val;
        }
    }
    Ptrim(der);
    int g[10]; Pgcd(ff,der,g);
    if (plen(g)>1) return 0;
    int xpoly[10]; memset(xpoly,0,sizeof(xpoly)); xpoly[1]=1;
    int xq[10],xq2[10],xq3[10],sub[10],gg[10];
    Ppowmod(xpoly,Q,ff,xq);
    Psub(xq,xpoly,sub); Pgcd(ff,sub,gg);
    int d1=plen(gg)-1;
    Ppowmod(xpoly,Q*Q,ff,xq2);
    Psub(xq2,xpoly,sub); Pgcd(ff,sub,gg);
    int d2tot=plen(gg)-1;
    Ppowmod(xpoly,Q*Q*Q,ff,xq3);
    Psub(xq3,xpoly,sub); Pgcd(ff,sub,gg);
    int d3tot=plen(gg)-1;
    int n1=d1, n2=(d2tot-d1)/2, n3=(d3tot-d1)/3;
    int rem=deg - n1 - 2*n2 - 3*n3;
    int nrest = (rem>0)?1:0;
    int cnt=n1+n2+n3+nrest;
    return (cnt%2)?-1:1;
}
int main(void) {
    init_field();
    long total=0;
    int negone=neg_t[1];
    #pragma omp parallel for collapse(2) reduction(+:total)
    for (int a=0;a<Q;a++) for (int b=0;b<Q;b++) for (int c=0;c<Q;c++) {
        int f[10]; memset(f,0,sizeof(f));
        /* Q=t^6+t^5, h=t^3+c t^2+b t+a, f=Q-h */
        f[0]=neg_t[a]; f[1]=neg_t[b]; f[2]=neg_t[c];
        f[3]=3; f[4]=3; f[5]=2; f[6]=1;
        total += mobius6(f);
    }
    printf("p=5 n=4 q=625 random high c5=2,c4=3,f_c3=3 D=3 S_3 = %ld\n", total);
    return 0;
}
