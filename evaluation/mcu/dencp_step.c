/* DEN-CP v2 online step for a Cortex-M4F BMS: envelope update + interval. Single precision. */
#include <stdint.h>
typedef struct { float z; } dencp_state;
static const float EDG[10] = {0.f,.05f,.1f,.2f,.3f,.7f,.8f,.9f,.95f,1.0001f};
static const float SIG[9]  = {.068f,.0096f,.0048f,.0049f,.0052f,.0061f,.0041f,.0048f,.0209f};
/* quantile table: [temp band 3][start type 2][SOC region 3] */
static const float QT[3][2][3] = {{{2.1f,1.3f,1.1f},{2.4f,1.5f,1.2f}},{{1.4f,0.9f,0.8f},{1.6f,1.0f,0.9f}},{{1.3f,0.8f,0.7f},{1.5f,0.9f,0.8f}}};
static inline uint32_t soc_bin(float s){ uint32_t i=0; while(i<8 && s>=EDG[i+1]) i++; return i; }
/* inputs: EKF outputs (s_hat, KH = K_soc*H_soc, Ks = K_soc), measured current I [A], dt [s] */
void dencp_step(dencp_state *st, float s_hat, float KH, float Ks, float I, float dt,
                float inv3600Q, uint32_t tband, uint32_t start, float *lo, float *hi)
{
    const float B_MAX = 0.025f, GQ = 0.04f, C0 = 0.005f;
    float c = 1.0f - KH; c = c < 0.f ? 0.f : (c > 1.f ? 1.f : c);
    float aI = I < 0.f ? -I : I;
    float Ksa = Ks < 0.f ? -Ks : Ks;
    st->z = c * st->z + dt * (B_MAX + GQ * aI) * inv3600Q + Ksa * SIG[soc_bin(s_hat)];
    uint32_t r = s_hat < 0.3f ? 0u : (s_hat < 0.9f ? 1u : 2u);
    float w = QT[tband][start][r] * (C0 + st->z);
    *lo = s_hat - w; *hi = s_hat + w;
}
