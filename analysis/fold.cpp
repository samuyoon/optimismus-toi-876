#include <cmath>
#include <algorithm>
#include <vector>
#include <cstdint>
using namespace std;
struct Pt {double t; float w; float y;};
struct Bin {float w,y;};
static inline Bin operator+(Bin a,Bin b){return {a.w+b.w,a.y+b.y};}
static inline Bin operator-(Bin a,Bin b){return {a.w-b.w,a.y-b.y};}
// Evaluate correlated trial frequencies separately.  Each sample stores inverse-variance weight and weighted fractional dimming.
extern "C" void fold(const int n,const double *t,const double *w,const double *f,
                      int nf,const double *freq,const int32_t *nb,const int32_t *width,
                      int nd,double *out){
    vector<Pt> z(n);
    double sw=0,sf=0;
    for(int i=0;i<n;i++){sw+=w[i];sf+=w[i]*f[i];}
    for(int i=0;i<n;i++){z[i]={t[i]-t[0],(float)w[i],(float)((sf/sw-f[i])*w[i])};}
    vector<Bin> hh(*max_element(nb,nb+nf)*2+2),cs(hh.size());
    for(int k=0;k<nf;k++){
        int b=nb[k],mx=width[k*nd+nd-1];
        double a=freq[k]*b;
        fill(hh.begin(),hh.begin()+b,Bin{0,0});
        // Fold with a single forward pass over monotonic times
        double edge=b;double prev=0;
        for(int i=0;i<n;i++){
            const double u=z[i].t*a;
            if(u>=edge){
                prev=edge;edge+=b;
                if(u>=edge){prev=floor(u/b)*b;edge=prev+b;}
            }
            const int q=(int)(u-prev);
            hh[q].w+=z[i].w;hh[q].y+=z[i].y;
        }
        copy_n(hh.begin(),mx,hh.begin()+b);
        cs[0]={0,0};
        for(int j=0;j<b+mx;j++)cs[j+1]=cs[j]+hh[j];
        float best=0,depth=0;
        int bph=0,blen=0;
        for(int j=0;j<nd;j++){
            int l=width[k*nd+j];
            if(l<1 || (j>0 && l==width[k*nd+j-1]))continue;
            float minwt=sw*l/b*.23f;
            for(int h=0;h<b;h++){
                Bin v=cs[h+l]-cs[h];
                float den=v.w*(1.0f-v.w/float(sw));
                if(v.y>0 && v.w>minwt && v.y*v.y>best*den && den>0){
                    best=v.y*v.y/den;
                    depth=v.y/den;
                    bph=h;blen=l;
                }
            }
        }
        out[k*4]=sqrt(best);out[k*4+1]=(bph+.5*blen)/b;
        out[k*4+2]=double(blen)/b;
        out[k*4+3]=depth;
    }
}
