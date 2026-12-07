#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <omp.h>
#include "flux.h"
#include "mclimiter.h"
	
	static inline float slope_minmod(float U_L, float U_C, float U_R, float dx){
	float dU_dx;
        float Forward  = (U_R - U_C) / dx;
        float Backward = (U_C - U_L) / dx;
        if (Backward * Forward < 0.0f) {
                dU_dx = 0.0f;
        } else if (fabsf(Forward) < fabsf(Backward)) {
                dU_dx = Forward;
        } else {
                dU_dx = Backward;
        }
        return dU_dx;
        }       

        static inline float slope_limit(int type_limiter, float U_L, float U_C, float U_R, float dx){
        float result;
        float m       = slope_minmod(U_L, U_C, U_R, dx);
        float Central = (U_R - U_L) / (2.0f*dx);
        if (type_limiter == MC) {
                if (fabsf(Central) > 2.0f*fabsf(m)) {
                        result = 2.0f*m;
                } else {
                        result = Central;
                }
        } else {
                result = m;
        }
        return result;
        }
	/*Van Leer Flux*/
	static inline void vanleer_weights(float U, float a, float *Z1, float *Z2){
	float M  = U / a;
	float Mc = 0.5f*(fabsf(M + 1.0f) - fabsf(M - 1.0f));   /* = clamp(M, -1, 1) */
	float t  = 1.0f - Mc*Mc;
	*Z1 = 0.25f*(Mc + 1.0f)*(Mc + 1.0f)*(2.0f - Mc);
	*Z2 = 0.25f*a*t*t;
	}

void Calculation(float *restrict u,float *restrict v,float *restrict a,float *restrict mass_F,float *restrict momentum_F_X,float *restrict momentum_F_Y,float *restrict mass_G,float *restrict momentum_G_X,float *restrict momentum_G_Y,float *restrict mass,float *restrict momentum_X,
float *restrict momentum_Y,float *restrict h,const int type,int type_limiter,int NX,int NY,float DX,float DY,float g){
	#pragma omp for	
	for (int i = 1; i < NX+2; i++){
			float wL = 1.0f, wR = 1.0f;
			int   offLL = 2*(NY+2);      /* 左格的左邊 = 第 i-2 列 */
			int   offRR = NY+2;          /* 右格的右邊 = 第 i+1 列 */
			int   offTT = 1;             /* Y 方向：上格的上面 = 第 j+1 格 */
			if (i == 1) {                /* 左格是第 0 列（ghost）：沒有第 -1 列 */
				wL = 0.0f;
				offLL = NY+2;
			}
			if (i == NX+1) {             /* 右格是第 NX+1 列（ghost）：沒有第 NX+2 列 */
				wR = 0.0f;
				offRR = 0;
				offTT = 0;
			}

			for (int j = 1; j < NY+2; j++){
				int index = i*(NY+2)+j;
				int kLL = index - offLL, kL = index - NY-2, kR = index, kRR = index + offRR;
            				float mass_l = mass[index-NY-2];
            				float mass_r = mass[index];
            				float u_X_l = u[index-NY-2];
            				float u_X_r = u[index];
					float v_Y_l = v[index-NY-2];
                                	float v_Y_r = v[index];
					float a_l = a[index-NY-2];   /* √(g·h)：在 ghost() 裡每格只算一次 */
					float a_r = a[index];
					if (j <= NY*96/200 || j >= NY*171/200) {
            					if (i == (NX/2)+1) {
                					mass_r = mass_l;
                					u_X_r = -u_X_l;
                					v_Y_r = v_Y_l;
							a_r = a_l;
            					}
            					else if (i == (NX/2)+2) {
                					mass_l = mass_r;
                					u_X_l = -u_X_r;
                					v_Y_l = v_Y_r;
							a_l = a_r;
            					}
        				}
					//float a_l = sqrtf(g*mass_l);   /* 2nd order：波速要用重建（和鏡射）後的面值，不能用格子的 a */
					//float a_r = sqrtf(g*mass_r);
            				float u_l = u_X_l;
            				float u_r = u_X_r;
					float v_l = v_Y_l;
					float v_r = v_Y_r;
            				float mass_left = mass_l * u_l;
            				float mass_right = mass_r * u_r;
            				float mom_left_X = mass_l * u_l * u_l + 0.5f*g*mass_l*mass_l;
            				float mom_right_X = mass_r * u_r * u_r + 0.5f*g*mass_r*mass_r;
					float mom_left_Y = mass_l * v_l * u_l;
                                	float mom_right_Y = mass_r * v_r * u_r; 
					
					if (type == FLUX_HLL) {
            					float SL1 = (u_l) - a_l;
            					float SR1 = (u_r) - a_r;
                                		float S1; //SL
						if (SL1 > SR1) {
    							S1 = SR1;
						} else {
    							S1 = SL1;
						}
						float SL2 = (u_l) + a_l;
						float SR2 = (u_r) + a_r;
						float S2; //SR
						if (SL2 > SR2) {
                                                	S2 = SL2;
                                        	} else {
                                                	S2 = SR2;
                                        	}
						if(S1 > 0){
							mass_F[index] = mass_left;
							momentum_F_X[index] = mom_left_X;
							momentum_F_Y[index] = mom_left_Y;
						}else if(S2 < 0){
							mass_F[index] = mass_right;
                                                	momentum_F_X[index] = mom_right_X;
                                                	momentum_F_Y[index] = mom_right_Y;
						}else{
            						mass_F[index] = (S2*mass_left - S1*mass_right)/(S2-S1) + S1*S2*(mass_r - mass_l)/(S2-S1);
            						momentum_F_X[index] = (S2*mom_left_X - S1*mom_right_X)/(S2-S1) + S1*S2*(mass_r * u_r - mass_l * u_l)/(S2-S1);
							momentum_F_Y[index] = (S2*mom_left_Y - S1*mom_right_Y)/(S2-S1) + S1*S2*(mass_r * v_r - mass_l * v_l)/(S2-S1);
						}
					}else if (type == FLUX_VANLEER){
						float Z1l, Z2l, Z1r, Z2r;
						vanleer_weights(u_l, a_l, &Z1l, &Z2l);
						vanleer_weights(u_r, a_r, &Z1r, &Z2r);
						float Z3r = Z1r - 1.0f;
						mass_F[index] = mass_left * Z1l + mass_l * Z2l - mass_right * Z3r - mass_r * Z2r;
						momentum_F_X[index] = mom_left_X * Z1l + mass_l * u_l * Z2l - mom_right_X * Z3r - mass_r * u_r * Z2r;
						momentum_F_Y[index] = mom_left_Y * Z1l + mass_l * v_l * Z2l - mom_right_Y * Z3r - mass_r * v_r * Z2r; 
					}else{
						float S_L = fabsf(u_l) + a_l;
                                        	float S_R = fabsf(u_r) + a_r;
                                        	float S;
                                        	if (S_L > S_R) {
                                                	S = S_L;
                                        	} else {
                                                	S = S_R;
                                        	}
                                        	mass_F[index] = 0.5f*(mass_left + mass_right) - 0.5f*S*(mass_r - mass_l);
                                        	momentum_F_X[index] = 0.5f*(mom_left_X + mom_right_X) - 0.5f*S*(mass_r * u_r - mass_l * u_l);
                                        	momentum_F_Y[index] = 0.5f*(mom_left_Y + mom_right_Y) - 0.5f*S*(mass_r * v_r - mass_l * v_l);
					}

				//int index = i*(NY+2)+j;
				//int index1 = i*(NIF_Y+2)+j;
				int kBB = index-2, kB = index-1, kT = index, kTT = index+offTT;
                                float mass_B = mass[index-1];
                                float mass_T = mass[index];
                                float u_X_B = u[index-1];
                                float u_X_T = u[index];
				float v_Y_B = v[index-1];
                                float v_Y_T = v[index];
				float a_B = a[index-1];       /* √(g·h)：在 ghost() 裡每格只算一次 */
				float a_T = a[index];
				if (j == 1) {                 // 下牆：鏡射重建後的面值
					mass_B = mass_T;  u_X_B = u_X_T;  v_Y_B = -v_Y_T;
				}
				if (j == NY+1) {              // 上牆
					mass_T = mass_B;  u_X_T = u_X_B;  v_Y_T = -v_Y_B;
				}
				if(i == (NX+2)/2){
					if(j == NY*96/200 +1){
						mass_B = mass_T;
						u_X_B = u_X_T;
						v_Y_B = -v_Y_T;
						a_B = a_T;
					}
					if(j == NY*171/200){
						mass_T = mass_B;
						u_X_T = u_X_B;
						v_Y_T = -v_Y_B;
						a_T = a_B;
					}
				}
				//float a_B = sqrtf(g*mass_B);   /* 2nd order：波速要用重建（和鏡射）後的面值 */
				//float a_T = sqrtf(g*mass_T);
                                float u_B = u_X_B;
                                float u_T = u_X_T;
				float v_B = v_Y_B;
				float v_T = v_Y_T;
                                float mass_Bottom = mass_B * v_B;
                                float mass_Top = mass_T * v_T;
                                float mom_Bottom_X = mass_B * u_B * v_B;
                                float mom_Top_X = mass_T * u_T * v_T;
				float mom_Bottom_Y = mass_B * v_B * v_B + 0.5f*g*mass_B*mass_B;
                                float mom_Top_Y = mass_T * v_T * v_T + 0.5f*g*mass_T*mass_T;
			
				if (type == FLUX_HLL) {
                                	float SB1 = (v_B) - a_B;
                                	float ST1 = (v_T) - a_T;
                                	float S1; //SL
                                	if (ST1 > SB1){
                                        	S1 = SB1;
                                	}else{
						S1 = ST1;
					}
					float SB2 = (v_B) + a_B;
                                	float ST2 = (v_T) + a_T;
                                	float S2; //SR
                                	if (ST2 > SB2){
                                        	S2 = ST2;
                                	}else{
                                        	S2 = SB2;
                                	}
					if(S1 > 0){
						mass_G[index] = mass_Bottom;
						momentum_G_X[index] = mom_Bottom_X;
						momentum_G_Y[index] = mom_Bottom_Y;
					}else if(S2 < 0){
						mass_G[index] = mass_Top;
                                        	momentum_G_X[index] = mom_Top_X;
                                        	momentum_G_Y[index] = mom_Top_Y;
					}else{
                                		mass_G[index] = (S2*mass_Bottom - S1*mass_Top)/(S2-S1) + S1*S2*(mass_T - mass_B)/(S2-S1);
                                		momentum_G_X[index] = (S2*mom_Bottom_X - S1*mom_Top_X)/(S2-S1) + S1*S2*(mass_T * u_T - mass_B * u_B)/(S2-S1);
						momentum_G_Y[index] = (S2*mom_Bottom_Y - S1*mom_Top_Y)/(S2-S1) + S1*S2*(mass_T * v_T - mass_B * v_B)/(S2-S1);
					}
				}else if (type == FLUX_VANLEER){
                                                float Z1b, Z2b, Z1t, Z2t;
                                                vanleer_weights(v_B, a_B, &Z1b, &Z2b);
                                                vanleer_weights(v_T, a_T, &Z1t, &Z2t);
                                                float Z3t = Z1t - 1.0f;
                                                mass_G[index] = mass_Bottom * Z1b + mass_B * Z2b - mass_Top * Z3t - mass_T * Z2t;
                                                momentum_G_X[index] = mom_Bottom_X * Z1b + mass_B * u_B * Z2b - mom_Top_X * Z3t - mass_T * u_T * Z2t;
                                                momentum_G_Y[index] = mom_Bottom_Y * Z1b + mass_B * v_B * Z2b - mom_Top_Y * Z3t - mass_T * v_T * Z2t; 
                                }else{
					float S_B = fabsf(v_B) + a_B;
                                	float S_T = fabsf(v_T) + a_T;
                                	float S;
                                	if (S_T > S_B){
                                        	S = S_T;
                                	}else{
                                        	S = S_B;
                                	}

                                	mass_G[index] = 0.5f*(mass_Bottom + mass_Top) - 0.5f*S*(mass_T - mass_B);
                                	momentum_G_X[index] = 0.5f*(mom_Bottom_X + mom_Top_X) - 0.5f*S*(mass_T * u_T - mass_B * u_B);
                                	momentum_G_Y[index] = 0.5f*(mom_Bottom_Y + mom_Top_Y) - 0.5f*S*(mass_T * v_T - mass_B * v_B);

				}
        		}
		}
}

/*		#pragma omp for
		//Y direction flux
		for (int i = 0; i < NX+2; i++){
                        for (int j = 0; j < NY+2; j++){
                                int index = i*(NY+2)+j;
				//int index1 = i*(NIF_Y+2)+j;
				int kBB = index-2, kB = index-1, kT = index, kTT = index+1;
                                float mass_B = mass[index-1];
                                float mass_T = mass[index];
                                float u_X_B = u[index-1];
                                float u_X_T = u[index];
				float v_Y_B = v[index-1];
                                float v_Y_T = v[index];
				if (j == 1) {                 // 下牆：鏡射重建後的面值
					mass_B = mass_T;  u_X_B = u_X_T;  v_Y_B = -v_Y_T;
				}
				if (j == NY+1) {              // 上牆
					mass_T = mass_B;  u_X_T = u_X_B;  v_Y_T = -v_Y_B;
				}
				if(i == (NX+2)/2){
					if(j == NY*96/200 +1){
						mass_B = mass_T;
						u_X_B = u_X_T;
						v_Y_B = -v_Y_T;
					}
					if(j == NY*171/200){
						mass_T = mass_B;
						u_X_T = u_X_B;
						v_Y_T = -v_Y_B;
					}
				}
                                float u_B = u_X_B;
                                float u_T = u_X_T;
				float v_B = v_Y_B;
				float v_T = v_Y_T;
                                float mass_Bottom = mass_B * v_B;
                                float mass_Top = mass_T * v_T;
                                float mom_Bottom_X = mass_B * u_B * v_B;
                                float mom_Top_X = mass_T * u_T * v_T;
				float mom_Bottom_Y = mass_B * v_B * v_B + 0.5f*g*mass_B*mass_B;
                                float mom_Top_Y = mass_T * v_T * v_T + 0.5f*g*mass_T*mass_T;
			
				if (type == FLUX_HLL) {
                                	float SB1 = (v_B) - sqrtf(g*mass_B);
                                	float ST1 = (v_T) - sqrtf(g*mass_T);
                                	float S1; //SL
                                	if (ST1 > SB1){
                                        	S1 = SB1;
                                	}else{
						S1 = ST1;
					}
					float SB2 = (v_B) + sqrtf(g*mass_B);
                                	float ST2 = (v_T) + sqrtf(g*mass_T);
                                	float S2; //SR
                                	if (ST2 > SB2){
                                        	S2 = ST2;
                                	}else{
                                        	S2 = SB2;
                                	}
					if(S1 > 0){
						mass_G[index] = mass_Bottom;
						momentum_G_X[index] = mom_Bottom_X;
						momentum_G_Y[index] = mom_Bottom_Y;
					}else if(S2 < 0){
						mass_G[index] = mass_Top;
                                        	momentum_G_X[index] = mom_Top_X;
                                        	momentum_G_Y[index] = mom_Top_Y;
					}else{
                                		mass_G[index] = (S2*mass_Bottom - S1*mass_Top)/(S2-S1) + S1*S2*(mass_T - mass_B)/(S2-S1);
                                		momentum_G_X[index] = (S2*mom_Bottom_X - S1*mom_Top_X)/(S2-S1) + S1*S2*(mass_T * u_T - mass_B * u_B)/(S2-S1);
						momentum_G_Y[index] = (S2*mom_Bottom_Y - S1*mom_Top_Y)/(S2-S1) + S1*S2*(mass_T * v_T - mass_B * v_B)/(S2-S1);
					}
				}else{
					float S_B = fabsf(v_B) + sqrtf(g*mass_B);
                                	float S_T = fabsf(v_T) + sqrtf(g*mass_T);
                                	float S;
                                	if (S_T > S_B){
                                        	S = S_T;
                                	}else{
                                        	S = S_B;
                                	}

                                	mass_G[index] = 0.5f*(mass_Bottom + mass_Top) - 0.5f*S*(mass_T - mass_B);
                                	momentum_G_X[index] = 0.5f*(mom_Bottom_X + mom_Top_X) - 0.5f*S*(mass_T * u_T - mass_B * u_B);
                                	momentum_G_Y[index] = 0.5f*(mom_Bottom_Y + mom_Top_Y) - 0.5f*S*(mass_T * v_T - mass_B * v_B);
				}
                        }
                }
}*/
