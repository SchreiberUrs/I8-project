/* Exact truncated products over the Fermat prime 65537. Python validates
   dimensions and allocates all arrays. One pass through the output rows
   avoids materializing the Cauchy-product gather used by the NumPy replay. */
#include <stdint.h>
#include <stddef.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API
#endif
API void jet_product(int n,int fields,const int32_t *starts,const int32_t *a,
                     const int32_t *b,const int64_t *x,const int64_t *y,int64_t *z) {
    for(int k=0;k<n;++k) {
        int64_t *target=z+(size_t)k*fields;
        for(int start=0;start<fields;start+=128) {
            int stop=start+128<fields?start+128:fields;
            uint64_t acc[128]={0};
            for(int q=starts[k];q<starts[k+1];++q) {
                const int64_t *u=x+(size_t)a[q]*fields+start;
                const int64_t *v=y+(size_t)b[q]*fields+start;
                for(int p=0;p<stop-start;++p)acc[p]+=(uint64_t)(uint32_t)u[p]*(uint32_t)v[p];
            }
            for(int p=0;p<stop-start;++p)target[start+p]=(int64_t)(acc[p]%65537u);
        }
    }
}
