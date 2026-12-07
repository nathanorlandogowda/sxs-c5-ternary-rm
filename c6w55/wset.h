/* exact set of fixed-length byte strings (open addressing on a 64-bit hash, full compare) */
typedef struct { int len; unsigned char *d; u64 *h; long n, cap; long *tab; long tsz; } WSet;
static u64 hbytes(const unsigned char*p,int len){ u64 h=1469598103934665603ULL; for(int i=0;i<len;i++){ h^=p[i]; h*=1099511628211ULL; } return mix64(h); }
static void ws_init(WSet*s,int len){ s->len=len; s->n=0; s->cap=1024; s->d=malloc((size_t)s->cap*len); s->h=malloc(8*s->cap); s->tsz=4096; s->tab=malloc(8*s->tsz); for(long i=0;i<s->tsz;i++) s->tab[i]=-1; }
static void ws_free(WSet*s){ free(s->d); free(s->h); free(s->tab); }
static void ws_rehash(WSet*s){ free(s->tab); s->tsz*=2; s->tab=malloc(8*s->tsz); for(long i=0;i<s->tsz;i++) s->tab[i]=-1;
  for(long j=0;j<s->n;j++){ long p=s->h[j]&(s->tsz-1); while(s->tab[p]>=0) p=(p+1)&(s->tsz-1); s->tab[p]=j; } }
static long ws_find(const WSet*s,const unsigned char*w,u64 h){ long p=h&(s->tsz-1); while(s->tab[p]>=0){ long j=s->tab[p]; if(s->h[j]==h&&!memcmp(s->d+(size_t)j*s->len,w,s->len)) return j; p=(p+1)&(s->tsz-1); } return -1; }
/* returns index; *isnew set */
static long ws_add(WSet*s,const unsigned char*w,int*isnew){ u64 h=hbytes(w,s->len); long j=ws_find(s,w,h); if(j>=0){ if(isnew)*isnew=0; return j; }
  if(s->n==s->cap){ s->cap*=2; s->d=realloc(s->d,(size_t)s->cap*s->len); s->h=realloc(s->h,8*s->cap); }
  memcpy(s->d+(size_t)s->n*s->len,w,s->len); s->h[s->n]=h; if(2*(s->n+1)>s->tsz) { s->n++; ws_rehash(s); } else { long p=h&(s->tsz-1); while(s->tab[p]>=0) p=(p+1)&(s->tsz-1); s->tab[p]=s->n; s->n++; }
  if(isnew)*isnew=1; return s->n-1; }
static unsigned char* ws_get(const WSet*s,long j){ return s->d+(size_t)j*s->len; }
