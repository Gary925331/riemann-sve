/* Test code I wrote quickly for Gary */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <malloc.h>
float *restrict p0, *restrict p1, *restrict p2, *restrict u0, *restrict u1, *restrict u2;
float *restrict f0, *restrict f1, *restrict f2;  // Fluxes
float *restrict h0, *restrict h1, *restrict h2;  // Fluxes
float *restrict fp0, *restrict fp1, *restrict fp2;  // Split flux (positive)
float *restrict fm0, *restrict fm1, *restrict fm2;  // Split flux (minus [negative])
float *restrict hp0, *restrict hp1, *restrict hp2;  // Split flux (positive)
float *restrict hm0, *restrict hm1, *restrict hm2;  // Split flux (minus [negative])
float *restrict Left_f0, *restrict Left_f1, *restrict Left_f2;
float *restrict Right_f0, *restrict Right_f1, *restrict Right_f2;
float *restrict Bottom_f0, *restrict Bottom_f1, *restrict Bottom_f2;
float *restrict Top_f0, *restrict Top_f1, *restrict Top_f2;
float *restrict a;  // Wave propagation speed
const int NX = 2000;
const int NY = 2000;
const int N = NX*NY;
const float G = 9.81;
const float L = 200.0;
const float H = 200.0;
const float DX = L/NX;
const float DY = H/NY;
const float CFL = 0.25;
float DT;
float DT_ON_DX, DT_ON_DY;
int NO_STEPS = 0;
const float TOTAL_TIME = 1.0; // Seconds for water
void Allocate_and_Init_Memory() {
    size_t alignment = 4096; int i, j, cell_index;
    size_t size = N*sizeof(float) + 4096;
    posix_memalign((void**)&p0, alignment, size);
    posix_memalign((void**)&p1, alignment, size);
    posix_memalign((void**)&p2, alignment, size);
    posix_memalign((void**)&u0, alignment, size);
    posix_memalign((void**)&u1, alignment, size);
    posix_memalign((void**)&u2, alignment, size);
    posix_memalign((void**)&f0, alignment, size);
    posix_memalign((void**)&f1, alignment, size);
    posix_memalign((void**)&f2, alignment, size);
    posix_memalign((void**)&h0, alignment, size);
    posix_memalign((void**)&h1, alignment, size);
    posix_memalign((void**)&h2, alignment, size);
    posix_memalign((void**)&fp0, alignment, size);
    posix_memalign((void**)&fp1, alignment, size);
    posix_memalign((void**)&fp2, alignment, size);
    posix_memalign((void**)&fm0, alignment, size);
    posix_memalign((void**)&fm1, alignment, size);
    posix_memalign((void**)&fm2, alignment, size);

    posix_memalign((void**)&hp0, alignment, size);
    posix_memalign((void**)&hp1, alignment, size);
    posix_memalign((void**)&hp2, alignment, size);
    posix_memalign((void**)&hm0, alignment, size);
    posix_memalign((void**)&hm1, alignment, size);
    posix_memalign((void**)&hm2, alignment, size);
    posix_memalign((void**)&Left_f0, alignment, size);
    posix_memalign((void**)&Left_f1, alignment, size);
    posix_memalign((void**)&Left_f2, alignment, size);
    posix_memalign((void**)&Right_f0, alignment, size);
    posix_memalign((void**)&Right_f1, alignment, size);
    posix_memalign((void**)&Right_f2, alignment, size);

    posix_memalign((void**)&Bottom_f0, alignment, size);
    posix_memalign((void**)&Bottom_f1, alignment, size);
    posix_memalign((void**)&Bottom_f2, alignment, size);
    posix_memalign((void**)&Top_f0, alignment, size);
    posix_memalign((void**)&Top_f1, alignment, size);
    posix_memalign((void**)&Top_f2, alignment, size);

    posix_memalign((void**)&a, alignment, size);
   
    p0 += 0*16;
    p1 += 25*16;
    p2 += 50*16;
    u0 += 11*16;
    u1 += 36*16;
    u2 += 61*16;
    f0 += 22*16;
    f1 += 47*16;
    f2 += 8*16;
    h0 += 33*16;
    h1 += 58*16;
    h2 += 19*16;
    fp0 += 44*16;
    fp1 += 5*16;
    fp2 += 30*16;
    fm0 += 55*16;
    fm1 += 16*16;
    fm2 += 41*16;
    hp0 += 2*16;
    hp1 += 27*16;
    hp2 += 52*16;
    hm0 += 13*16;
    hm1 += 38*16;
    hm2 += 63*16;
    Left_f0 += 24*16;
    Left_f1 += 49*16;
    Left_f2 += 10*16;
    Right_f0 += 35*16;
    Right_f1 += 60*16;
    Right_f2 += 21*16;
    Bottom_f0 += 46*16;
    Bottom_f1 += 7*16;
    Bottom_f2 += 32*16;
    Top_f0 += 57*16;
    Top_f1 += 18*16;
    Top_f2 += 43*16;
    a += 4*16; 

    // Set up the problem - 2D dam break
    cell_index = 0;
    for (i = 0; i < NX; i++) {
    	for (j = 0; j < NY; j++) {
            if (i > 0.5*NX) {
                p0[cell_index] = 5.0; p1[cell_index] = 0.0; p2[cell_index] = 0.0;
            } else {
                p0[cell_index] = 10.0; p1[cell_index] = 0.0; p2[cell_index] = 0.0;
            }
            cell_index++;
        }
    }
}


void Free_Memory() {
    free(p0 - 0*16); free(p1 - 25*16); free(p2 - 50*16);
    free(u0 - 11*16); free(u1 - 36*16); free(u2 - 61*16);
    free(f0 - 22*16); free(f1 - 47*16); free(f2 - 8*16);
    free(h0 - 33*16); free(h1 - 58*16); free(h2 - 19*16);
    free(fp0 - 44*16); free(fp1 - 5*16); free(fp2 - 30*16);
    free(fm0 - 55*16); free(fm1 - 16*16); free(fm2 - 41*16);
    free(hp0 - 2*16); free(hp1 - 27*16); free(hp2 - 52*16);
    free(hm0 - 13*16); free(hm1 - 38*16); free(hm2 - 63*16);
    free(a - 4*16);
    free(Left_f0 - 24*16); free(Left_f1 - 49*16); free(Left_f2 - 10*16); 
    free(Right_f0 - 35*16); free(Right_f1 - 60*16); free(Right_f2 - 21*16); 
    free(Bottom_f0 - 46*16); free(Bottom_f1 - 7*16); free(Bottom_f2 - 32*16);
    free(Top_f0 - 57*16); free(Top_f1 - 18*16); free(Top_f2 - 43*16); 
}

void Compute_U_from_P() {
    int cell;
    for (cell = 0; cell < N; cell++) {
        u0[cell] = p0[cell];
        u1[cell] = p0[cell]*p1[cell];
        u2[cell] = p0[cell]*p2[cell];
    }
    // Update DT based on desired CFL
    DT = (CFL/(20.0))*DX; // Estimated!
    DT_ON_DX = DT/DX;
    DT_ON_DY = DT/DY;   
}

void Update_U_from_F() {
    int index, i, j;
    // We shall break this down into two parts
    // i) Compute the cell left and right fluxes using serial computation, and then
    // ii) Compute the update to U based on these using SVE
    index = 0;
    // printf("Updating stencil (neighbour values)\n");
    for (i = 0; i < NX; i++) {
        for (j = 0; j < NY; j++) {
            // X boundary conditions
            // These need to be corrected
            if (i == 0) {
                // Left end boundary condition - reflective in x direction
                Left_f0[index] = -fm0[index];
                Left_f1[index] = fm1[index];
                Left_f2[index] = -fm2[index];
                // Compute Right contribution using fm(index+1)
                Right_f0[index] = fm0[index+NY];
                Right_f1[index] = fm1[index+NY];
                Right_f2[index] = fm2[index+NY];
            } else if (i == (NX - 1)) {
                // Right end reflective boundary condition
                Left_f0[index] = fp0[index-NY];
                Left_f1[index] = fp1[index-NY];
                Left_f2[index] = fp2[index-NY];
                // Reflective conditions for Right
                Right_f0[index] = -fp0[index];
                Right_f1[index] = fp1[index];
                Right_f2[index] = -fp2[index];
            } else {
                // Now we need to check if there is a wall before we apply reflective conditions
                // This only applies in the X direction!
                int wall_cell = (int)(0.5*NX);
                // Need to check left of the wall
                if ((i == wall_cell) && ((j < 0.48*NY) || (j > 0.85*NY))) {
                    // Right end reflective boundary condition
                    Left_f0[index] = fp0[index-NY];
                    Left_f1[index] = fp1[index-NY];
                    Left_f2[index] = fp2[index-NY];
                    // Reflective conditions for Right
                    Right_f0[index] = -fp0[index];
                    Right_f1[index] = fp1[index];
                    Right_f2[index] = -fp2[index];
                } else if ((i == (wall_cell+1)) && ((j < 0.48*NY) || (j > 0.85*NY))) {
                    Left_f0[index] = -fm0[index];
                    Left_f1[index] = fm1[index];
                    Left_f2[index] = -fm2[index];
                    // Compute Right contribution using fm(index+1)
                    Right_f0[index] = fm0[index+NY];
                    Right_f1[index] = fm1[index+NY];
                    Right_f2[index] = fm2[index+NY];               
                } else {
                    Left_f0[index] = fp0[index-NY];
                    Left_f1[index] = fp1[index-NY];
                    Left_f2[index] = fp2[index-NY];
                    Right_f0[index] = fm0[index+NY];
                    Right_f1[index] = fm1[index+NY];
                    Right_f2[index] = fm2[index+NY];
                }
            }

            // Y boundary condition
            if (j == 0) {
                // Bottom Boundary conditions are reflected in the y direction
                Bottom_f0[index] = -hm0[index];
                Bottom_f1[index] = -hm1[index];
                Bottom_f2[index] = hm2[index];
                // Grab the Right contribution
                Top_f0[index] = hm0[index+1];
                Top_f1[index] = hm1[index+1];
                Top_f2[index] = hm2[index+1];
            } else if (j == (NY - 1)) {
                // Bottom is fine
                Bottom_f0[index] = hp0[index-1];
                Bottom_f1[index] = hp1[index-1];
                Bottom_f2[index] = hp2[index-1];
                // Top is reflected in y direction
                Top_f0[index] = -hp0[index];
                Top_f1[index] = -hp1[index];
                Top_f2[index] = hp2[index];
            } else {
                // Internal cell in y direction
                Bottom_f0[index] = hp0[index-1];
                Bottom_f1[index] = hp1[index-1];
                Bottom_f2[index] = hp2[index-1];
                Top_f0[index] = hm0[index+1];
                Top_f1[index] = hm1[index+1];
                Top_f2[index] = hm2[index+1];
            }

            // Increment the index
            index++;
        }
    }

    // Update the state
    // dU = dU - PHI*(FP - FM + FR - FL)
    for (index = 0; index < N; index++) {    
        // Update X Contributions
        u0[index] = u0[index] - DT_ON_DX*(fp0[index] - fm0[index] + Right_f0[index] - Left_f0[index]);
        u1[index] = u1[index] - DT_ON_DX*(fp1[index] - fm1[index] + Right_f1[index] - Left_f1[index]);
        u2[index] = u2[index] - DT_ON_DX*(fp2[index] - fm2[index] + Right_f2[index] - Left_f2[index]);
        // Update Y Contributions
        u0[index] = u0[index] - DT_ON_DY*(hp0[index] - hm0[index] + Top_f0[index] - Bottom_f0[index]);
        u1[index] = u1[index] - DT_ON_DY*(hp1[index] - hm1[index] + Top_f1[index] - Bottom_f1[index]);
        u2[index] = u2[index] - DT_ON_DY*(hp2[index] - hm2[index] + Top_f2[index] - Bottom_f2[index]);
    }
}

void Compute_F_from_P() {
    int cell;
    float Z1, Z2, Z3, M, P, Mc;

    for (cell = 0; cell < N; cell++) {

        /* X Direction */
        // This isn't the mach number, but it is the critical number (Froud number)
        M = p1[cell]/a[cell];
	Mc = 0.5f*(fabsf(M + 1.0f) - fabsf(M - 1.0f)); //For supercritical flow Fr > 1, F+ = F and F- = 0; whereas if Fr < -1, F+ = 0 and F- = F 
        // Z invariants
        Z1 = 0.25f*(Mc + 1.0f)*(Mc + 1.0f)*(2.0f - Mc);
        Z2 = 0.25f*a[cell]*(1.0f-Mc*Mc)*(1.0f-Mc*Mc);
        Z3 = Z1 - 1.0f;
        // Fluxes of conserved quantities
        f0[cell] = u1[cell];
        f1[cell] = u1[cell]*p1[cell] + 0.5f*G*p0[cell]*p0[cell];
        f2[cell] = u1[cell]*p2[cell];

        // Split fluxes - positive
        // FP[:,:,0] = F[:,:,0]*Z1 + U[:,:,0]*Z2
        fp0[cell] = f0[cell]*Z1 + u0[cell]*Z2;
        fp1[cell] = f1[cell]*Z1 + u1[cell]*Z2;
        fp2[cell] = f2[cell]*Z1 + u2[cell]*Z2;

        // Split fluxes - negative
        // FM[:,:,0] = -F[:,:,0]*Z3 - U[:,:,0]*Z2
        fm0[cell] = -f0[cell]*Z3 - u0[cell]*Z2;
        fm1[cell] = -f1[cell]*Z3 - u1[cell]*Z2;
        fm2[cell] = -f2[cell]*Z3 - u2[cell]*Z2;

        /* Y Direction */
        M = p2[cell]/a[cell];
	Mc = 0.5f*(fabsf(M + 1.0f) - fabsf(M - 1.0f)); //For supercritical flow Fr > 1, F+ = F and F- = 0; whereas if Fr < -1, F+ = 0 and F- = F
        // Z invariants
        Z1 = 0.25f*(Mc + 1.0f)*(Mc + 1.0f)*(2.0f - Mc);
        Z2 = 0.25f*a[cell]*(1.0f-Mc*Mc)*(1.0f-Mc*Mc);
        Z3 = Z1 - 1.0f;
        // Fluxes of conserved quantities
        h0[cell] = u2[cell];
        h1[cell] = u2[cell]*p1[cell];
        h2[cell] = u2[cell]*p2[cell] + 0.5f*G*p0[cell]*p0[cell];

        // Split fluxes - positive
        // FP[:,:,0] = F[:,:,0]*Z1 + U[:,:,0]*Z2
        hp0[cell] = h0[cell]*Z1 + u0[cell]*Z2;
        hp1[cell] = h1[cell]*Z1 + u1[cell]*Z2;
        hp2[cell] = h2[cell]*Z1 + u2[cell]*Z2;

        // Split fluxes - negative
        // FM[:,:,0] = -F[:,:,0]*Z3 - U[:,:,0]*Z2
        hm0[cell] = -h0[cell]*Z3 - u0[cell]*Z2;
        hm1[cell] = -h1[cell]*Z3 - u1[cell]*Z2;
        hm2[cell] = -h2[cell]*Z3 - u2[cell]*Z2;
    }
}

void Compute_P_from_U() {
    int cell;
    for (cell = 0; cell < N; cell++) {
        p0[cell] = u0[cell];
        p1[cell] = u1[cell]/u0[cell];
        p2[cell] = u2[cell]/u0[cell];
        a[cell] = sqrtf(G*p0[cell]);
    }
}


void Save_Results() {
    FILE *fptr;
    int i, j, index;
    float cx, cy;
    index = 0;
    printf("Saving to file\n");
    fptr = fopen("results.dat", "w");
    for (i = 0; i < NX; i++) {
        for (j = 0; j < NY; j++) {
            cx = (i+0.5)*DX;
            cy = (j+0.5)*DY;
            fprintf(fptr, "%e\t%e\t%e\t%e\t%e\n", cx, cy, p0[index], p1[index], p2[index]);
            index++;
        }
    }
    // Close the file
    fclose(fptr);
    printf("Completed saving data\n");
}


int main() {
    int i;
    float time = 0.0;
    // Allocate
    Allocate_and_Init_Memory();
    #ifdef SHOW_OFFSETS
    // Build with -DSHOW_OFFSETS: print where each array starts inside its 4 KB page, then exit.
    {
        const char *names[] = {"p0","p1","p2","u0","u1","u2","f0","f1","f2","h0","h1","h2",
                               "fp0","fp1","fp2","fm0","fm1","fm2","hp0","hp1","hp2","hm0","hm1","hm2",
                               "Left_f0","Left_f1","Left_f2","Right_f0","Right_f1","Right_f2",
                               "Bottom_f0","Bottom_f1","Bottom_f2","Top_f0","Top_f1","Top_f2","a"};
        float *ptrs[] = {p0,p1,p2,u0,u1,u2,f0,f1,f2,h0,h1,h2,
                         fp0,fp1,fp2,fm0,fm1,fm2,hp0,hp1,hp2,hm0,hm1,hm2,
                         Left_f0,Left_f1,Left_f2,Right_f0,Right_f1,Right_f2,
                         Bottom_f0,Bottom_f1,Bottom_f2,Top_f0,Top_f1,Top_f2,a};
        printf("%-10s %18s %14s %7s\n", "array", "address", "addr mod 4096", "L1 set");
        for (i = 0; i < 37; i++) {
            unsigned long addr = (unsigned long)ptrs[i];
            printf("%-10s %18p %14lu %7lu\n", names[i], (void*)ptrs[i], addr % 4096, (addr % 4096) / 64);
        }
        return 0;
    }
    #endif
    // Compute U from P
    Compute_U_from_P();
    Compute_P_from_U();
    //printf("%p %p %p %p\n", p0, p1, u0, fp0);
    // Take some timesteps
    while (time < TOTAL_TIME) {
        // Compute split fluxes (Fp, Fm) from primitives P (i.e. density, temperature etc)
        Compute_F_from_P();
        // Update conserved quantities U based on fluxes of conserved quantities
        Update_U_from_F();
        // Update primitives based on conserved quantities (i.e. energy to temperature)
        Compute_P_from_U();
        // Increment time
        time += DT;
        NO_STEPS += 1;
    }

    printf("Completed in %d steps\n", NO_STEPS);
    Save_Results();

    // Free
    Free_Memory();
}
