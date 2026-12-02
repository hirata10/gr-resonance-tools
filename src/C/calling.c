#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "CKerr.h"
#include <omp.h>
#include "globalpars_c.h"

#define N_LINES_MAX 30000

#ifdef IS_GAMMA
/* LEGACY (outdated; no Makefile target): calls the legacy omega_dot (Gamma.c), which has no mass ratios and a mode sum */
/* fixed at nmax = kmax = mmax = 1. Use IS_GAMMA_EQ17 (debug tool GAMMA_EQ17) instead. */
int main(){
	double jstep[3];
	int  n_res_inner, k_res_inner, m_res_inner, n_res_outer, k_res_outer, nl;
	double ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer;
	double astar, M, radius_outer, delta_t = 1e-4;
	//double apo_res, peri, incline, mass, spin, radius_outer, guess1, guess2;
	double Gamma[2];

	printf("Enter inner body pericenter: ");
	scanf("%lf", &rp_inner);
	printf("Enter inner body apocenter: ");
	scanf("%lf", &ra_inner);
	printf("Enter inner body inlincation angle (radians): ");
	scanf("%lf", &I_inner);

	printf("Enter outer pericenter: ");
	scanf("%lf", &rp_outer);
	printf("Enter outer apocenter: ");
	scanf("%lf", &ra_outer);
	printf("Enter outer inlincation angle (radians): ");
	scanf("%lf", &I_outer);

	printf("Enter central mass: ");
	scanf("%lf", &M);
	printf("Enter spin parameter of BH: ");
	scanf("%lf", &astar);
	printf("Enter radius of outer orbit (if applicable): ");
	scanf("%lf", &radius_outer);
	

	printf("Number of modes and mode vectors for inner and outer body: ");
	scanf("%i %i %i %i %i %i", &nl, &n_res_inner, &k_res_inner, &m_res_inner, &n_res_outer, &k_res_outer);

	omega_dot(nl, n_res_inner, k_res_inner, m_res_inner, n_res_outer, k_res_outer, ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer, astar, M, radius_outer, delta_t, Gamma);
	//omega_dot(nl, n, k, m, apo_res, peri, incline, spin, mass, radius_outer, 1e-4, Gamma);
	printf("Gamma for the inner and outer bodies are: %lg %lg \n", Gamma[0], Gamma[1]);
	//for (j=0;j<nl*nmax*kmax*mmax;j++){printf("%2d \t\t %19.12lE \n", j, J_dot_r[j]);}
	return(0);
}
#endif

#ifdef IS_RESFIND_APO
int main(){
	int j;
	int n, k, m;
	double step, next_step, Omega_condition;
	double apo_res, peri, incline, mass, spin, radius_outer, guess1, guess2;

	printf("Enter pericenter: ");
	scanf("%lf", &peri);
	printf("Enter inlincation angle (radians): ");
	scanf("%lf", &incline);
	printf("Enter central mass: ");
	scanf("%lf", &mass);
	printf("Enter spin parameter of BH: ");
	scanf("%lf", &spin);
	printf("Enter radius of outer orbit: ");
	scanf("%lf", &radius_outer);
	//printf("Enter corresponding apocenter at resonance: ");
	//scanf("%lf", &apo_res);

	//printf("Number of modes and max n,k,m: ");
	//scanf("%i %i %i %i", &nl, &nmax, &kmax, &mmax);

	printf("Enter mode vector: ");
	scanf("%i %i %i", &n, &k, &m);

	/* Set up interval for bisection to find resonant apocenter */
	printf("Enter interval to find resonant apocenter: ");
	scanf("%lf %lf", &guess1, &guess2);

	//printf("Mode vector for outer orbit: ");
	//scanf("%i %i %i", &n_res_outer, &k_res_outer, &m_res_outer);

	// guess1 = peri + 1.5;
	// guess2 = peri +  200.; // NOTE: Trying a smaller outer ra guess due to retrograde orbits being weird
	// guess2 = radius_outer - 2.; This works fine for most prograde orbits

	apo_res = find_resonance_apo_OuterCirc(n, k, m, radius_outer, guess1, guess2, peri, incline, spin, mass);

	printf("Apocenter for this resonance is = %.15g \n", apo_res);
	#if 0
	for (j = 0; j < 1000; j++){
		step = (guess2 - guess1)/1000;
		next_step = guess1 + step * j;
		Omega_condition = ra_rp_I2Omega_OuterCirc(n, k, m, radius_outer, next_step, peri, incline, spin, mass);
		printf("%i %lg %lg \n", j, next_step, Omega_condition);
	}
	#endif
	
	//for (j=0;j<nl*nmax*kmax*mmax;j++){printf("%2d \t\t %19.12lE \n", j, J_dot_r[j]);}
	return(0);
}
#endif

#ifdef IS_RESFIND_APO_GENERIC
int main(){
	int n_inner, k_inner, m_inner, n_outer, k_outer;
	double apo_res, mass, spin, guess1, guess2;
	double rp_inner, I_inner, ra_outer, rp_outer, I_outer;

	printf("First Body Data (will solve for unknown apocenter): \n");
	printf("Enter pericenter: ");
	scanf("%lf", &rp_inner);
	printf("Enter inlincation angle (radians): ");
	scanf("%lf", &I_inner);
	printf("Second Body Data (full orbit data): \n");
	printf("Enter apocenter: ");
	scanf("%lf", &ra_outer);
	printf("Enter pericenter: ");
	scanf("%lf", &rp_outer);
	printf("Enter inlincation angle (radians): ");
	scanf("%lf", &I_outer);
	printf("Enter central mass: ");
	scanf("%lf", &mass);
	printf("Enter spin parameter of BH: ");
	scanf("%lf", &spin);

	printf("Enter First and Second body mode vector (nkm)_First (nk)_Second: ");
	scanf("%i %i %i %i %i", &n_inner, &k_inner, &m_inner, &n_outer, &k_outer);

	/* Set up interval for bisection to find resonant apocenter */
	printf("Enter interval to find resonant apocenter: ");
	scanf("%lf %lf", &guess1, &guess2);

	apo_res = find_resonance_apo_OuterGeneric(n_inner, k_inner, m_inner, n_outer, k_outer, guess1, guess2, rp_inner, I_inner, ra_outer, rp_outer, I_outer, spin, mass);

	printf("Apocenter for this resonance is = %.15g \n", apo_res);

	return(0);
}
#endif

#ifdef IS_J_DOT_SF
/* Self-force J_dot and (E,Q,L)_dot of one orbit: d(J/mu_body)/dt in physical time (units of M), with the body's mass ratio in it */
/* Usage: J_r J_theta J_phi nmax kmax mmax nl_self mass spin mu_body omp_threads veclib_threads Nr Nt */
/* mu_body = (body mass)/M, like mu_inner and mu_outer in pars.txt */
/* The same 14 inputs can come from stdin instead (no arguments), e.g. J2J_DOT_SF_OMP < sf.input > sf.output */
int main(int argc, char **argv){
	setvbuf(stdout, NULL, _IOLBF, 0);
	int j;
	double J[3], EQL[3], anc[3], Omega[3], Minv[9], M_res[9], Ident[9];
	double J_dot_sf[3], EQL_dot_sf[3];
	double angle_space, angle_step, L_dot[50], Kepler_torque[50];
	// int nmax = GLOBALPAR_nmax, kmax = GLOBALPAR_kmax, mmax = GLOBALPAR_mmax, nl_self = GLOBALPAR_nl_self;
	int nmax, kmax, mmax, nl_self, Nr, Nt;
	double mass, spin, mu_body, radius_outer = 0.;
	int omp_threads;
	int veclib_threads;

	/* Input Js on command line */
	if (argc==15){
		sscanf(argv[1], "%lg", &J[0]);
		sscanf(argv[2], "%lg", &J[1]);
		sscanf(argv[3], "%lg", &J[2]);
		sscanf(argv[4], "%d", &nmax);
		sscanf(argv[5], "%d", &kmax);
		sscanf(argv[6], "%d", &mmax);
		sscanf(argv[7], "%d", &nl_self);
		sscanf(argv[8], "%lg", &mass);
		sscanf(argv[9], "%lg", &spin);
		sscanf(argv[10], "%lg", &mu_body);
		sscanf(argv[11], "%d", &omp_threads);
		sscanf(argv[12], "%d", &veclib_threads);
		sscanf(argv[13], "%d", &Nr);
		sscanf(argv[14], "%d", &Nt);
	}

	else if (argc==1){
    // stdin mode (works with < file)
    	if (scanf("%lf %lf %lf %d %d %d %d %lf %lf %lf %d %d %d %d",
              &J[0], &J[1], &J[2],
			  &nmax, &kmax, &mmax, &nl_self,
			  &mass, &spin, &mu_body,
			&omp_threads, &veclib_threads,
			&Nr, &Nt) != 14) {

        fprintf(stderr, "Error: expected 14 inputs: J_r J_theta J_phi nmax kmax mmax nl_self mass spin mu_body omp_threads veclib_threads Nr Nt\n");
        return 1;
    	}
	}

	else {
		/* Any other number of arguments (for example the 13 of the argument list without mu_body) is an error, not a silent wait on stdin */
		fprintf(stderr, "Error: expected 14 inputs (J_r J_theta J_phi nmax kmax mmax nl_self mass spin mu_body omp_threads veclib_threads Nr Nt), or none to read them from stdin\n");
		return 1;
	}

		/* Check thread inputs */
	if (omp_threads < 1 || veclib_threads < 1) {
    	fprintf(stderr,
            	"Error: thread counts must be >= 1\n");
    	return 1;
	}

	/* Check the mass ratio */
	if (!(mu_body > 0.)) {
		fprintf(stderr, "Error: mu_body must be > 0\n");
		return 1;
	}

	/* Set OpenMP thread count */
	omp_set_num_threads(omp_threads);

	/* Set vecLib thread count */
	#ifdef __APPLE__
	char veclib_threads_str[16];
	snprintf(veclib_threads_str, sizeof(veclib_threads_str), "%d", veclib_threads);

	setenv("VECLIB_MAXIMUM_THREADS", veclib_threads_str, 1);
	#endif
	
	CKerr_J2EQL(J, EQL, mass, spin);
	CKerr_EQL2J(EQL, J, mass, spin, anc);

	double I = anc[0];
	double rp = anc[1];
	double ra = anc[2];

	double eccen = (ra - rp) / (ra + rp);

	printf("I, rp, ra, eccentricity: %.15g %.15g %.15g %.15g \n", I, rp, ra, eccen);
	printf("Number of radial and theta integration steps: %i %i \n", Nr, Nt);
	printf("Mass ratio of the body (mu_body): %.15g \n", mu_body);

	printf("EQL: %.15g %.15g %.15g \n", EQL[0], EQL[1], EQL[2]);
	CKerr_Minverse(J, Minv, mass, spin);
	invertMatrix(Minv, M_res); // From kerrphase.c; computes the matrix of partial derivatives of EQL w.r.t Js
	CKerr_Minv2Omega(Minv, Omega);
	printf("Omega[r, theta, phi]: %.15g %.15g %.15g \n", Omega[0], Omega[1], Omega[2]);


		/* Test that M and Minv are inverses */
	for (int i = 0; i < 3; i++) {
    	for (int j = 0; j < 3; j++) {
			Ident[i * 3 + j] = 0.0;   // reset accumulator
        	for (int k = 0; k < 3; k++) {
            	Ident[i * 3 + j] += Minv[i * 3 + k] * M_res[k * 3 + j];
        	}
    	}
	}

	for (int i = 0; i < 9; i++)
	{
		printf("Minv[%d] = %12.5le \n", i, Minv[i]);
	}

	for (int i = 0; i < 9; i++)
	{
		printf("M_res[%d] = %12.5le \n", i, M_res[i]);
	}
	
	for (int i = 0; i < 9; i++)
	{
		printf("Minv.M = Ident[%d] = %12.5le \n", i, Ident[i]);
	}

	#ifdef SINGLEVALUE
	printf("About to compute self-force J_dots in serial \n");
	clock_t start = clock();
	J_dot_selfforce(nl_self, nmax, kmax, mmax, ra, rp, radius_outer, I, mass, spin, J_dot_sf);
	clock_t end = clock();
	double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
	printf("Time = %.6f s\n", elapsed);

	/* The serial J_dot_selfforce is legacy code (see J_dot.c): it has no mass-ratio argument, returns the rate for a unit */
	/* mass ratio, and uses a fixed 28 x 14 grid whatever Nr and Nt are. */
	/* Apply mu_body here, so that this build prints the same d(J/mu_body)/dt in physical time as the OpenMP build */
	for (j = 0; j < 3; j++){J_dot_sf[j] *= mu_body;}

	printf("J_dot_r_sf = %.15g \n", J_dot_sf[0]);
	printf("J_dot_theta_sf = %.15g \n", J_dot_sf[1]);
	printf("J_dot_phi_sf = %.15g \n", J_dot_sf[2]);

	/* Computes EQL_dot_sf from J_dot_sf */
	EQL_dot_sf[0] = M_res[0] * J_dot_sf[0] + M_res[3] * J_dot_sf[1] + M_res[6] * J_dot_sf[2];
	EQL_dot_sf[1] = M_res[1] * J_dot_sf[0] + M_res[4] * J_dot_sf[1] + M_res[7] * J_dot_sf[2];
	EQL_dot_sf[2] = M_res[2] * J_dot_sf[0] + M_res[5] * J_dot_sf[1] + M_res[8] * J_dot_sf[2];

	printf("EQL_dot_sf = %.15g %.15g %.15g \n", EQL_dot_sf[0], EQL_dot_sf[1], EQL_dot_sf[2]);
	#endif

	#ifdef SINGLEVALUE_OMP
	printf("About to compute self-force J_dots using OpenMP \n");

	printf("=== OpenMP run info ===\n");

	#pragma omp parallel
	{
    		#pragma omp single
    			{
        			printf("Threads available: %d\n", omp_get_num_threads());
    			}
	}

	double t0 = omp_get_wtime();
	/* mu_body from the input: J_dot_sf is d(J/mu_body)/dt in physical time (units of M), as in the J evolution (step 4) */
	J_dot_selfforce_openmp(nl_self, nmax, kmax, mmax, Nr, Nt, ra, rp, I, mu_body, mass, spin, J_dot_sf);
	double t1 = omp_get_wtime();
	printf("Time = %.6f s\n", t1 - t0);

	printf("J_dot_r_sf = %.15g \n", J_dot_sf[0]);
	printf("J_dot_theta_sf = %.15g \n", J_dot_sf[1]);
	printf("J_dot_phi_sf = %.15g \n", J_dot_sf[2]);

	/* Computes EQL_dot_sf from J_dot_sf */
	EQL_dot_sf[0] = M_res[0] * J_dot_sf[0] + M_res[3] * J_dot_sf[1] + M_res[6] * J_dot_sf[2];
	EQL_dot_sf[1] = M_res[1] * J_dot_sf[0] + M_res[4] * J_dot_sf[1] + M_res[7] * J_dot_sf[2];
	EQL_dot_sf[2] = M_res[2] * J_dot_sf[0] + M_res[5] * J_dot_sf[1] + M_res[8] * J_dot_sf[2];

	printf("EQL_dot_sf = %.15g %.15g %.15g \n", EQL_dot_sf[0], EQL_dot_sf[1], EQL_dot_sf[2]);
	#endif

	return(0);
}
#endif

#ifdef IS_J_DOT_TIDAL
int main(int argc, char **argv){
	setvbuf(stdout, NULL, _IOLBF, 0);
	int j;
	double J_dot_r, J_dot_theta, J_dot_phi;
	double J_dot_r_tidal, J_dot_theta_tidal, J_dot_phi_tidal;
	double J_dot_sf[3], J_dot_td_inner[3], J_dot_td_outer[3], EQL_dot_tidal_inner[3], EQL_dot_tidal_outer[3];
	double J_inner[3], J_outer[3], EQL_inner[3], EQL_outer[3], anc_inner[3], anc_outer[3];
	double angle_space, angle_step, L_dot[50], Jr_dot[50], Jtheta_dot[50], Kepler_torque[50];
	double Minv_inner[9], Minv_outer[9], M_res_inner[9], M_res_outer[9], Ident_inner[9], Ident_outer[9], Omega_inner[3], Omega_outer[3];
	int nl = GLOBALPAR_nl_res, nmax = GLOBALPAR_nmax, kmax = GLOBALPAR_kmax, mmax = GLOBALPAR_mmax, nl_self = GLOBALPAR_nl_self, N_res = GLOBALPAR_N_res;
	int n_res_inner, k_res_inner, m_res_inner;
	int n_res_outer, k_res_outer, m_res_outer;
	double ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer, radius_outer=0., guess1, guess2, angle_torus;
	// double mass = GLOBALPAR_M, spin = GLOBALPAR_astar, mu_outer = GLOBALPAR_mu_outer;
	double mass, spin, mu_outer, mu_inner;
	int omp_threads;
	int veclib_threads;

	if (argc == 20) {
    // command-line mode
    sscanf(argv[1], "%lf", &J_inner[0]);
    sscanf(argv[2], "%lf", &J_inner[1]);
    sscanf(argv[3], "%lf", &J_inner[2]);
    sscanf(argv[4], "%lf", &J_outer[0]);
    sscanf(argv[5], "%lf", &J_outer[1]);
    sscanf(argv[6], "%lf", &J_outer[2]);
    sscanf(argv[7], "%d", &n_res_inner);
    sscanf(argv[8], "%d", &k_res_inner);
    sscanf(argv[9], "%d", &m_res_inner);
    sscanf(argv[10], "%d", &n_res_outer);
    sscanf(argv[11], "%d", &k_res_outer);
    sscanf(argv[12], "%d", &m_res_outer);
    sscanf(argv[13], "%lf", &angle_torus);
	sscanf(argv[14], "%lf", &mass);
    sscanf(argv[15], "%lf", &spin);
	sscanf(argv[16], "%lf", &mu_inner);
    sscanf(argv[17], "%lf", &mu_outer);
	sscanf(argv[18], "%d", &omp_threads);
    sscanf(argv[19], "%d", &veclib_threads);
	} 
	else {
    // stdin mode (works with < file)
    	if (scanf("%lf %lf %lf %lf %lf %lf %d %d %d %d %d %d %lf %lf %lf %lf %lf %d %d",
              &J_inner[0], &J_inner[1], &J_inner[2],
              &J_outer[0], &J_outer[1], &J_outer[2],
              &n_res_inner, &k_res_inner, &m_res_inner,
              &n_res_outer, &k_res_outer, &m_res_outer,
              &angle_torus, &mass, &spin, &mu_inner, &mu_outer, &omp_threads, &veclib_threads) != 19) {

        fprintf(stderr, "Error: expected 19 inputs\n");
        return 1;
    	}
	}
	/* Check thread inputs */
	if (omp_threads < 1 || veclib_threads < 1) {
    	fprintf(stderr,
            	"Error: thread counts must be >= 1\n");
    	return 1;
	}

	/* Set OpenMP thread count */
	omp_set_num_threads(omp_threads);

	/* Set vecLib thread count */
	#ifdef __APPLE__
	char veclib_threads_str[16];
	snprintf(veclib_threads_str, sizeof(veclib_threads_str), "%d", veclib_threads);

	setenv("VECLIB_MAXIMUM_THREADS", veclib_threads_str, 1);
	#endif

	/* Inner Body data */
	CKerr_J2EQL(J_inner, EQL_inner, mass, spin);
	CKerr_EQL2J(EQL_inner, J_inner, mass, spin, anc_inner);
	CKerr_Minverse(J_inner, Minv_inner, mass, spin);
	invertMatrix(Minv_inner, M_res_inner); // From kerrphase.c; computes the matrix of partial derivatives of EQL w.r.t Js
	CKerr_Minv2Omega(Minv_inner, Omega_inner);

	CKerr_J2EQL(J_outer, EQL_outer, mass, spin);
	CKerr_EQL2J(EQL_outer, J_outer, mass, spin, anc_outer);
	CKerr_Minverse(J_outer, Minv_outer, mass, spin);
	invertMatrix(Minv_outer, M_res_outer); // From kerrphase.c; computes the matrix of partial derivatives of EQL w.r.t Js
	CKerr_Minv2Omega(Minv_outer, Omega_outer);
	
	double Delta_omega = (n_res_outer * Omega_outer[0] + k_res_outer * Omega_outer[1] + m_res_outer * Omega_outer[2]) - (n_res_inner * Omega_inner[0] + k_res_inner * Omega_inner[1] + m_res_inner * Omega_inner[2]);

	I_inner = anc_inner[0];
	rp_inner = anc_inner[1];
	ra_inner = anc_inner[2];

	I_outer = anc_outer[0];
	rp_outer = anc_outer[1];
	ra_outer = anc_outer[2];


	double e_inner = (ra_inner - rp_inner) / (ra_inner + rp_inner);
	double e_outer = (ra_outer - rp_outer) / (ra_outer + rp_outer);



	/* Test that M and Minv are inverses */
	for (int i = 0; i < 3; i++) {
    	for (int j = 0; j < 3; j++) {
        	Ident_inner[i * 3 + j] = 0.0;
			Ident_outer[i * 3 + j] = 0.0;   // reset accumulator
        	for (int k = 0; k < 3; k++) {
            	Ident_inner[i * 3 + j] += Minv_inner[i * 3 + k] * M_res_inner[k * 3 + j];
				Ident_outer[i * 3 + j] += Minv_outer[i * 3 + k] * M_res_outer[k * 3 + j];
        	}
    	}
	}

	for (int i = 0; i < 9; i++)
	{
		printf("Minv_inner[%d] = %12.5le \n", i, Minv_inner[i]);
	}

	for (int i = 0; i < 9; i++)
	{
		printf("M_res_inner[%d] = %12.5le \n", i, M_res_inner[i]);
	}
	
	for (int i = 0; i < 9; i++)
	{
		printf("Minv.M = Ident[%d] = %12.5le \n", i, Ident_inner[i]);
	}

	for (int i = 0; i < 9; i++)
	{
		printf("Minv_outer[%d] = %12.5le \n", i, Minv_outer[i]);
	}

	for (int i = 0; i < 9; i++)
	{
		printf("M_res_outer[%d] = %12.5le \n", i, M_res_outer[i]);
	}
	
	for (int i = 0; i < 9; i++)
	{
		printf("Minv.M = Ident[%d] = %12.5le \n", i, Ident_outer[i]);
	}
	

	// Delta_EQL_dot_tidal[0] = M_res[0] * J_dot_td[0] + M_res[3] * J_dot_td[1] + M_res[6] * J_dot_td[2];
	// Delta_EQL_dot_tidal[1] = M_res[1] * J_dot_td[0] + M_res[4] * J_dot_td[1] + M_res[7] * J_dot_td[2];
	// Delta_EQL_dot_tidal[2] = M_res[2] * J_dot_td[0] + M_res[5] * J_dot_td[1] + M_res[8] * J_dot_td[2];

	printf("nl_res: %i N_res: %i \n", nl, N_res);
	printf("SMBH M: %lg spin: %lg \n", mass, spin);
	printf("Resonance modes (n,k,m): inner: (%i, %i, %i) outer: (%i, %i,% i) \n", n_res_inner, k_res_inner, m_res_inner, n_res_outer, k_res_outer, m_res_outer);
	printf("Resonance (Jr, Jtheta, Jphi): inner: (%lg, %lg, %lg) outer: (%lg, %lg, %lg)\n", J_inner[0], J_inner[1], J_inner[2], J_outer[0], J_outer[1], J_outer[2]);
	printf("Resonance (Omegar, Omegatheta, Omegaphi): inner: (%12.5le, %12.5le, %12.5le) outer: (%12.5le, %12.5le, %12.5le)\n", Omega_inner[0], Omega_inner[1], Omega_inner[2], Omega_outer[0], Omega_outer[1], Omega_outer[2]);
	printf("Resonance condition (omega_outer - omega_inner) = %12.5le \n", Delta_omega);

	printf("I_inner, rp_inner, ra_inner, eccen_inner: %lg %lg %lg %lg \n", I_inner, rp_inner, ra_inner, e_inner);
	printf("I_outer, rp_outer, ra_outer, eccen_outer: %lg %lg %lg %lg \n", I_outer, rp_outer, ra_outer, e_outer);
	printf("Inner and Outer EQL: inner: (%lg, %lg, %lg) outer: (%lg, %lg, %lg) \n", EQL_inner[0], EQL_inner[1], EQL_inner[2], EQL_outer[0], EQL_outer[1], EQL_outer[2]);
	
	#ifdef SINGLEVALUE
	printf("ONLY compute tidal J_dots and EQL_dots for INNER configs (EMRI interior to perturber)\n");
	printf("About to compute tidal J_dots and EQL_dots \n");
	clock_t start = clock();
	J_dot_tidal(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, radius_outer, I_inner, ra_outer, rp_outer, I_outer, mass, spin, angle_torus, mu_outer, J_dot_td_inner);
	clock_t end = clock();
	double elapsed = (double)(end - start) / CLOCKS_PER_SEC;

	printf("Time = %.6f s\n", elapsed);

	printf("J_dot_r_tidal = %.15g \n", J_dot_td_inner[0]);
	printf("J_dot_theta_tidal = %.15g \n", J_dot_td_inner[1]);
	printf("J_dot_phi_tidal = %.15g \n", J_dot_td_inner[2]);

	/* Computes EQL_dot_tidal from J_dot_tidal */
	EQL_dot_tidal_inner[0] = M_res_inner[0] * J_dot_td_inner[0] + M_res_inner[3] * J_dot_td_inner[1] + M_res_inner[6] * J_dot_td_inner[2];
	EQL_dot_tidal_inner[1] = M_res_inner[1] * J_dot_td_inner[0] + M_res_inner[4] * J_dot_td_inner[1] + M_res_inner[7] * J_dot_td_inner[2];
	EQL_dot_tidal_inner[2] = M_res_inner[2] * J_dot_td_inner[0] + M_res_inner[5] * J_dot_td_inner[1] + M_res_inner[8] * J_dot_td_inner[2];

	printf("EQL_dot_tidal = %.15g %.15g %.15g \n", EQL_dot_tidal_inner[0], EQL_dot_tidal_inner[1], EQL_dot_tidal_inner[2]);

	// printf("Keplerian J_dot_phi at resonance = %lg \n", J_dot_phi_Kepler(1.0, radius_outer, apo_res, peri, incline));
	#endif

	#ifdef SINGLEVALUE_OMP
	printf("=== OpenMP run info ===\n");

	#pragma omp parallel
	{
    		#pragma omp single
    			{
        			printf("Threads available: %d\n", omp_get_num_threads());
    			}
	}

	printf("About to compute tidal J_dots and EQL_dots using OpenMP \n");
	double t0 = omp_get_wtime();
	J_dot_tidal_openmp(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, radius_outer, I_inner, ra_outer, rp_outer, I_outer, mass, spin, angle_torus, mu_inner, mu_outer, J_dot_td_inner, J_dot_td_outer);
	double t1 = omp_get_wtime();
	printf("Time = %.6f s\n", t1 - t0);

	printf("J_dot_r_tidal_inner = %.15g \n", J_dot_td_inner[0]);
	printf("J_dot_theta_tidal_inner = %.15g \n", J_dot_td_inner[1]);
	printf("J_dot_phi_tidal_inner = %.15g \n", J_dot_td_inner[2]);

	printf("J_dot_r_tidal_outer = %.15g \n", J_dot_td_outer[0]);
	printf("J_dot_theta_tidal_outer = %.15g \n", J_dot_td_outer[1]);
	printf("J_dot_phi_tidal_outer = %.15g \n", J_dot_td_outer[2]);
	
	/* Computes EQL_dot_tidal from J_dot_tidal_inner */
	EQL_dot_tidal_inner[0] = M_res_inner[0] * J_dot_td_inner[0] + M_res_inner[3] * J_dot_td_inner[1] + M_res_inner[6] * J_dot_td_inner[2];
	EQL_dot_tidal_inner[1] = M_res_inner[1] * J_dot_td_inner[0] + M_res_inner[4] * J_dot_td_inner[1] + M_res_inner[7] * J_dot_td_inner[2];
	EQL_dot_tidal_inner[2] = M_res_inner[2] * J_dot_td_inner[0] + M_res_inner[5] * J_dot_td_inner[1] + M_res_inner[8] * J_dot_td_inner[2];

	printf("EQL_dot_tidal_inner = %.15g %.15g %.15g \n", EQL_dot_tidal_inner[0], EQL_dot_tidal_inner[1], EQL_dot_tidal_inner[2]);

	/* Computes EQL_dot_tidal from J_dot_tidal_outer */
	EQL_dot_tidal_outer[0] = M_res_outer[0] * J_dot_td_outer[0] + M_res_outer[3] * J_dot_td_outer[1] + M_res_outer[6] * J_dot_td_outer[2];
	EQL_dot_tidal_outer[1] = M_res_outer[1] * J_dot_td_outer[0] + M_res_outer[4] * J_dot_td_outer[1] + M_res_outer[7] * J_dot_td_outer[2];
	EQL_dot_tidal_outer[2] = M_res_outer[2] * J_dot_td_outer[0] + M_res_outer[5] * J_dot_td_outer[1] + M_res_outer[8] * J_dot_td_outer[2];

	printf("EQL_dot_tidal_outer = %.15g %.15g %.15g \n", EQL_dot_tidal_outer[0], EQL_dot_tidal_outer[1], EQL_dot_tidal_outer[2]);

	// printf("Keplerian J_dot_phi at resonance = %lg \n", J_dot_phi_Kepler(1.0, radius_outer, apo_res, peri, incline));
	#endif

	#ifdef FROM_AMP
	/* The quantities of SINGLEVALUE_OMP from the two routines that step 6 is built on: J_dot_tidal_amplitudes_openmp (the tidal */
	/* resonance amplitudes of each harmonic, before any angle is applied) and J_dot_tidal_from_amplitudes (the tidal J_dot of both */
	/* bodies at angle_torus). The l range and the orbit grid are those of step 6: nl_res_extend, Nr_res, Nt_res of pars.txt. */
	/* With nl_res_extend = 0 and a 42 x 42 grid the sum has the terms of J_dot_tidal_openmp, so the lines below can be compared */
	/* with the output of SINGLEVALUE_OMP. */
	#ifndef GLOBALPAR_nl_res_extend
	#define GLOBALPAR_nl_res_extend 0 /* pars.txt without the entry: nl_res values of l from max(2, s|m|), as J_dot_tidal_openmp */
	#endif
	#ifndef GLOBALPAR_Nr_res
	#define GLOBALPAR_Nr_res 42 /* pars.txt without the entries: the 42 x 42 orbit grid written into J_dot_tidal_openmp */
	#endif
	#ifndef GLOBALPAR_Nt_res
	#define GLOBALPAR_Nt_res 42
	#endif
	printf("=== OpenMP run info ===\n");

	#pragma omp parallel
	{
    		#pragma omp single
    			{
        			printf("Threads available: %d\n", omp_get_num_threads());
    			}
	}

	int n_used = 0, status_amp;
	double *amp = (double*)malloc((size_t)(4 * N_res * sizeof(double)));
	if (!amp) {
		fprintf(stderr, "Error: memory allocation failed\n");
		return 1;
	}

	printf("About to compute tidal J_dots and EQL_dots from the tidal resonance amplitudes using OpenMP \n");
	printf("Tidal sum: nl_res = %d, nl_res_extend = %d, N_res = %d, orbit grid Nr x Nt = %d x %d \n", nl, GLOBALPAR_nl_res_extend, N_res, GLOBALPAR_Nr_res, GLOBALPAR_Nt_res);
	double t0 = omp_get_wtime();
	status_amp = J_dot_tidal_amplitudes_openmp(nl, GLOBALPAR_nl_res_extend, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer, mass, spin, GLOBALPAR_Nr_res, GLOBALPAR_Nt_res, amp, NULL, NULL, &n_used);
	if (status_amp != 0) {
		fprintf(stderr, "Error: J_dot_tidal_amplitudes_openmp returned %d\n", status_amp);
		return 1;
	}
	J_dot_tidal_from_amplitudes(N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, amp, angle_torus, mu_inner, mu_outer, J_dot_td_inner, J_dot_td_outer);
	double t1 = omp_get_wtime();
	printf("Time = %.6f s\n", t1 - t0);
	printf("Harmonics summed: %d of %d \n", n_used, N_res);

	printf("J_dot_r_tidal_inner = %.15g \n", J_dot_td_inner[0]);
	printf("J_dot_theta_tidal_inner = %.15g \n", J_dot_td_inner[1]);
	printf("J_dot_phi_tidal_inner = %.15g \n", J_dot_td_inner[2]);

	printf("J_dot_r_tidal_outer = %.15g \n", J_dot_td_outer[0]);
	printf("J_dot_theta_tidal_outer = %.15g \n", J_dot_td_outer[1]);
	printf("J_dot_phi_tidal_outer = %.15g \n", J_dot_td_outer[2]);

	/* Computes EQL_dot_tidal from J_dot_tidal_inner */
	EQL_dot_tidal_inner[0] = M_res_inner[0] * J_dot_td_inner[0] + M_res_inner[3] * J_dot_td_inner[1] + M_res_inner[6] * J_dot_td_inner[2];
	EQL_dot_tidal_inner[1] = M_res_inner[1] * J_dot_td_inner[0] + M_res_inner[4] * J_dot_td_inner[1] + M_res_inner[7] * J_dot_td_inner[2];
	EQL_dot_tidal_inner[2] = M_res_inner[2] * J_dot_td_inner[0] + M_res_inner[5] * J_dot_td_inner[1] + M_res_inner[8] * J_dot_td_inner[2];

	printf("EQL_dot_tidal_inner = %.15g %.15g %.15g \n", EQL_dot_tidal_inner[0], EQL_dot_tidal_inner[1], EQL_dot_tidal_inner[2]);

	/* Computes EQL_dot_tidal from J_dot_tidal_outer */
	EQL_dot_tidal_outer[0] = M_res_outer[0] * J_dot_td_outer[0] + M_res_outer[3] * J_dot_td_outer[1] + M_res_outer[6] * J_dot_td_outer[2];
	EQL_dot_tidal_outer[1] = M_res_outer[1] * J_dot_td_outer[0] + M_res_outer[4] * J_dot_td_outer[1] + M_res_outer[7] * J_dot_td_outer[2];
	EQL_dot_tidal_outer[2] = M_res_outer[2] * J_dot_td_outer[0] + M_res_outer[5] * J_dot_td_outer[1] + M_res_outer[8] * J_dot_td_outer[2];

	printf("EQL_dot_tidal_outer = %.15g %.15g %.15g \n", EQL_dot_tidal_outer[0], EQL_dot_tidal_outer[1], EQL_dot_tidal_outer[2]);

	free((char*)amp);
	#endif

	#ifdef LOOPANGLE
	printf("About to start angle for loop for tidal J_dots \n");
	printf("i \t angle_step \t Jr_dot_inner \t Jtheta_dot_inner \t L_dot_inner \t E_dot_inner \t Q_dot_inner \t Jr_dot_outer \t Jtheta_dot_outer \t L_dot_outer \t E_dot_outer \t Q_dot_outer \n------------\n");
	double t0 = omp_get_wtime();
	for (j = 0; j < 50; j++){
		angle_space = 2 * M_PI / 50;
		angle_step = j * angle_space;
		// J_dot_tidal(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, radius_outer, I_inner, ra_outer, rp_outer, I_outer, mass, spin, angle_step, mu_outer, J_dot_td_inner);
		J_dot_tidal_openmp(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, radius_outer, I_inner, ra_outer, rp_outer, I_outer, mass, spin, angle_step, mu_inner, mu_outer, J_dot_td_inner, J_dot_td_outer);

		/* Computes EQL_dot_tidal from J_dot_tidal_inner */
		EQL_dot_tidal_inner[0] = M_res_inner[0] * J_dot_td_inner[0] + M_res_inner[3] * J_dot_td_inner[1] + M_res_inner[6] * J_dot_td_inner[2];
		EQL_dot_tidal_inner[1] = M_res_inner[1] * J_dot_td_inner[0] + M_res_inner[4] * J_dot_td_inner[1] + M_res_inner[7] * J_dot_td_inner[2];
		EQL_dot_tidal_inner[2] = M_res_inner[2] * J_dot_td_inner[0] + M_res_inner[5] * J_dot_td_inner[1] + M_res_inner[8] * J_dot_td_inner[2];

		/* Computes EQL_dot_tidal from J_dot_tidal_outer */
		EQL_dot_tidal_outer[0] = M_res_outer[0] * J_dot_td_outer[0] + M_res_outer[3] * J_dot_td_outer[1] + M_res_outer[6] * J_dot_td_outer[2];
		EQL_dot_tidal_outer[1] = M_res_outer[1] * J_dot_td_outer[0] + M_res_outer[4] * J_dot_td_outer[1] + M_res_outer[7] * J_dot_td_outer[2];
		EQL_dot_tidal_outer[2] = M_res_outer[2] * J_dot_td_outer[0] + M_res_outer[5] * J_dot_td_outer[1] + M_res_outer[8] * J_dot_td_outer[2];
		// Kepler_torque[j] = J_dot_phi_Kepler(1.0, radius_outer, apo_res, peri, incline, angle_step);
		// printf("%i \t %lg \t %12.5le \t %12.5le \t %12.5le \n", j, angle_step, Jr_dot[j], Jtheta_dot[j], L_dot[j]);
		printf("%i \t %.9g \t %.15g \t %.15g \t %.15g \t %.15g \t %.15g \t %.15g \t %.15g \t %.15g \t %.15g \t %.15g \n", j, angle_step, J_dot_td_inner[0], J_dot_td_inner[1], J_dot_td_inner[2], EQL_dot_tidal_inner[0], EQL_dot_tidal_inner[1], J_dot_td_outer[0], J_dot_td_outer[1], J_dot_td_outer[2], EQL_dot_tidal_outer[0], EQL_dot_tidal_outer[1]);
	}
	double t1 = omp_get_wtime();
	printf("Time = %.6f s\n", t1 - t0);
	#endif
	return(0);
}
#endif

#ifdef IS_J2EQL
int main(int argc, char **argv){
	double J[3], EQL[3], anc[3];
	double apo, peri, inc;
	double mass, spin;

	/* Look for Jr, J_theta, and J_phi and mass and spin of SMBH on command line */
	sscanf(argv[1], "%lg", &J[0]);
	sscanf(argv[2], "%lg", &J[1]);
	sscanf(argv[3], "%lg", &J[2]);
	sscanf(argv[4], "%lg", &mass);
	sscanf(argv[5], "%lg", &spin);

	CKerr_J2EQL(J, EQL, mass, spin);
	CKerr_EQL2J(EQL, J, mass, spin, anc);

	double I = anc[0];
	double rp = anc[1];
	double ra = anc[2];


	double eccen = (ra - rp) / (ra + rp);

	printf("I, rp, ra, eccentricity: %.15g %.15g %.15g %.15g \n", I, rp, ra, eccen);

	printf("EQL: %.15g %.15g %.15g \n", EQL[0], EQL[1], EQL[2]);

	return(0);
}
#endif

#ifdef IS_ORBIT2J
//TODO: Clean up how we discern between circular, eccentric, equatorial, and inclined orbits
int main(int argc, char **argv){
	double J[3], EQL[3], Omega[3], anc[3], info[6];
	double apo, peri, inc, radius;
	double Minv[9], M_res[9];
	// double mass = GLOBALPAR_M, spin = GLOBALPAR_astar;
	double mass, spin;

	/* Look for apocenter, pericenter, and inclination on command line */
	/* For CIRCULAR equatorial orbits, set apo, peri, and inc to zero on command line */

	if (argc == 7){
    	// command-line mode
   		sscanf(argv[1], "%lg", &apo);
    	sscanf(argv[2], "%lg", &peri);
    	sscanf(argv[3], "%lg", &inc);
    	sscanf(argv[4], "%lg", &radius);
		sscanf(argv[5], "%lg", &mass);
    	sscanf(argv[6], "%lg", &spin);
	} 
	else {
    	// stdin mode (works with < file or typing)
    if (scanf("%lf %lf %lf %lf %lf %lf", &apo, &peri, &inc, &radius, &mass, &spin) != 6) {
        fprintf(stderr, "Error: need 6 numbers\n");
        return 1;
    	}
	}

	if (apo == 0 && peri == 0 && inc == 0)
	{
		printf("Orbit is circular and equatorial \n");
		CKerr_getData_CircEq(mass, spin, radius, info);
		printf("E and L: %.15g, %.15g \n", info[1], info[0]);
		EQL[0] = info[1];
		EQL[1] = 0.;
		EQL[2] = info[0];
		double EQL_test[3];
		CKerr_EQL2J(EQL, J, mass, spin, anc);
		CKerr_J2EQL(J, EQL_test, mass, spin);
		double Omega_circ = 1 / (radius * sqrt(radius) + spin); // In units where M = 1
		printf("calling.c: (EQL2J): J_r, J_theta, J_phi: %.15g %.15g %.15g \n", J[0], J[1], J[2]);
		printf("calling.c: (J2EQL): EQL: %.15g %.15g %.15g \n", EQL_test[0], EQL_test[1], EQL_test[2]);
		printf("calling.c: (getL_CircEq): L: %.15g \n", CKerr_getL_CircEq(mass, spin, radius));
		printf("Omega_phi: %.15g \n", Omega_circ);
		printf("inclination: %.15g, pericenter: %.15g, apocenter: %.15g \n", anc[0], anc[1], anc[2]);
	}

	else
	{
		printf("Orbit is elliptical and inclined \n");
		// Convert the orbit data to EQL
		ra_rp_I2EQL(apo, EQL, peri, inc, spin, mass);
		printf("EQL: %.15g, %.15g, %.15g \n", EQL[0], EQL[1], EQL[2]);

		// Convert EQL to J and check anc matches inputted orbit data (anc[0] = inclination, anc[1] = pericenter, anc[2] = apocenter)
		int flag_EQL2J = CKerr_EQL2J(EQL, J, mass, spin, anc);
		printf("J_r, J_theta, J_phi, flag_EQL2J: %.15g %.15g %.15g %d \n", J[0], J[1], J[2], flag_EQL2J);
		CKerr_Minverse(J, Minv, mass, spin);
		// invertMatrix(Minv, M_res); // From kerrphase.c; computes the matrix of partial derivatives of EQL w.r.t Js
		CKerr_Minv2Omega(Minv, Omega);

		double eccen = (anc[2] - anc[1]) / (anc[2] + anc[1]);
		printf("Omega_r, Omega_theta, Omega_phi: %.15g %.15g %.15g \n", Omega[0], Omega[1], Omega[2]);
		printf("eccentricity: %.15g \n", eccen);

		double err_apo_rel = (anc[2] - apo) / apo;
		double err_peri_rel = (anc[1] - peri) / peri;
		double err_inc_rel = (anc[0] - inc) / inc;

		printf("rel. error for apo: %12.5le, peri: %12.5le, inclination: %12.5le \n", err_apo_rel, err_peri_rel, err_inc_rel);
	}

	return(0);
}
#endif


#ifdef IS_CHECK_RES_COND
int main(int argc, char **argv){
	setvbuf(stdout, NULL, _IOLBF, 0);
	double J_inner[3], J_outer[3], EQL_inner[3], EQL_outer[3], anc_inner[3], anc_outer[3];
	double Minv_inner[9], Minv_outer[9], Omega_inner[3], Omega_outer[3];
	int n_res_inner, k_res_inner, m_res_inner;
	int n_res_outer, k_res_outer, m_res_outer;
	double ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer;
	// double mass = GLOBALPAR_M, spin = GLOBALPAR_astar;
	double mass, spin;

	if (argc == 15) {
    // command-line mode
    sscanf(argv[1], "%lf", &J_inner[0]);
    sscanf(argv[2], "%lf", &J_inner[1]);
    sscanf(argv[3], "%lf", &J_inner[2]);
    sscanf(argv[4], "%lf", &J_outer[0]);
    sscanf(argv[5], "%lf", &J_outer[1]);
    sscanf(argv[6], "%lf", &J_outer[2]);
    sscanf(argv[7], "%d", &n_res_inner);
    sscanf(argv[8], "%d", &k_res_inner);
    sscanf(argv[9], "%d", &m_res_inner);
    sscanf(argv[10], "%d", &n_res_outer);
    sscanf(argv[11], "%d", &k_res_outer);
    sscanf(argv[12], "%d", &m_res_outer);
	sscanf(argv[13], "%lf", &mass);
    sscanf(argv[14], "%lf", &spin);

	} 
	else {
    // stdin mode (works with < file)
    	if (scanf("%lf %lf %lf %lf %lf %lf %d %d %d %d %d %d %lf %lf",
              &J_inner[0], &J_inner[1], &J_inner[2],
              &J_outer[0], &J_outer[1], &J_outer[2],
              &n_res_inner, &k_res_inner, &m_res_inner,
              &n_res_outer, &k_res_outer, &m_res_outer, &mass, &spin) != 14) {

        fprintf(stderr, "Error: expected 14 inputs\n");
        return 1;
    	}
	}
	
	// sscanf(argv[1], "%lg", &J_inner[0]);
	// sscanf(argv[2], "%lg", &J_inner[1]);
	// sscanf(argv[3], "%lg", &J_inner[2]);
	// sscanf(argv[4], "%lg", &J_outer[0]);
	// sscanf(argv[5], "%lg", &J_outer[1]);
	// sscanf(argv[6], "%lg", &J_outer[2]);
	// sscanf(argv[7], "%d", &n_res_inner);
	// sscanf(argv[8], "%d", &k_res_inner);
	// sscanf(argv[9], "%d", &m_res_inner);
	// sscanf(argv[10], "%d", &n_res_outer);
	// sscanf(argv[11], "%d", &k_res_outer);
	// sscanf(argv[12], "%d", &m_res_outer);
	// sscanf(argv[13], "%lg", &angle_torus);

	#if 0
	// printf("Enter inner pericenter: ");
	// scanf("%lf", &rp_inner);
	// printf("Enter inner inlincation angle (radians): ");
	// scanf("%lf", &I_inner);
	// printf("Enter central mass: ");
	// scanf("%lf", &mass);
	// printf("Enter spin parameter of BH: ");
	// scanf("%lf", &spin);
	printf("Enter radius of outer orbit (if applicable): ");
	scanf("%lf", &radius_outer);
	// printf("Enter inner apocenter: ");
	// scanf("%lf", &ra_inner);

	// printf("Enter outer pericenter: ");
	// scanf("%lf", &rp_outer);
	// printf("Enter outer inlincation angle (radians): ");
	// scanf("%lf", &I_outer);
	// printf("Enter outer apocenter: ");
	// scanf("%lf", &ra_outer);

	printf("Enter J_inner components: ");
	scanf("%lg %lg %lg", &J_inner[0], &J_inner[1], &J_inner[2]);

	printf("Enter J_outer components: ");
	scanf("%lg %lg %lg", &J_outer[0], &J_outer[1], &J_outer[2]);

	#endif

	CKerr_J2EQL(J_inner, EQL_inner, mass, spin);
	CKerr_EQL2J(EQL_inner, J_inner, mass, spin, anc_inner);
	CKerr_Minverse(J_inner, Minv_inner, mass, spin);
	CKerr_Minv2Omega(Minv_inner, Omega_inner);

	CKerr_J2EQL(J_outer, EQL_outer, mass, spin);
	CKerr_EQL2J(EQL_outer, J_outer, mass, spin, anc_outer);
	CKerr_Minverse(J_outer, Minv_outer, mass, spin);
	CKerr_Minv2Omega(Minv_outer, Omega_outer);
	
	double Delta_omega = (n_res_outer * Omega_outer[0] + k_res_outer * Omega_outer[1] + m_res_outer * Omega_outer[2]) - (n_res_inner * Omega_inner[0] + k_res_inner * Omega_inner[1] + m_res_inner * Omega_inner[2]);

	I_inner = anc_inner[0];
	rp_inner = anc_inner[1];
	ra_inner = anc_inner[2];

	I_outer = anc_outer[0];
	rp_outer = anc_outer[1];
	ra_outer = anc_outer[2];


	// printf("Mode vector for inner orbit: ");
	// scanf("%i %i %i", &n_res_inner, &k_res_inner, &m_res_inner);

	// printf("Number of resonance terms: ");
	// scanf("%i", &N_res);

	// printf("Mode vector for outer orbit: ");
	// scanf("%i %i %i", &n_res_outer, &k_res_outer, &m_res_outer);

	double e_inner = (ra_inner - rp_inner) / (ra_inner + rp_inner);
	double e_outer = (ra_outer - rp_outer) / (ra_outer + rp_outer);

	printf("SMBH M: %lg spin: %lg \n", mass, spin);
	printf("Resonance modes (n,k,m): inner: (%i, %i, %i) outer: (%i, %i,% i) \n", n_res_inner, k_res_inner, m_res_inner, n_res_outer, k_res_outer, m_res_outer);
	printf("Resonance (Jr, Jtheta, Jphi): inner: (%lg, %lg, %lg) outer: (%lg, %lg, %lg)\n", J_inner[0], J_inner[1], J_inner[2], J_outer[0], J_outer[1], J_outer[2]);
	printf("Resonance (Omegar, Omegatheta, Omegaphi): inner: (%12.5le, %12.5le, %12.5le) outer: (%12.5le, %12.5le, %12.5le)\n", Omega_inner[0], Omega_inner[1], Omega_inner[2], Omega_outer[0], Omega_outer[1], Omega_outer[2]);
	printf("Resonance condition (omega_outer - omega_inner) = %12.5le \n", Delta_omega);

	printf("I_inner, rp_inner, ra_inner, eccen_inner: %lg %lg %lg %lg \n", I_inner, rp_inner, ra_inner, e_inner);
	printf("I_outer, rp_outer, ra_outer, eccen_outer: %lg %lg %lg %lg \n", I_outer, rp_outer, ra_outer, e_outer);
	printf("Inner and Outer EQL: inner: (%lg, %lg, %lg) outer: (%lg, %lg, %lg) \n", EQL_inner[0], EQL_inner[1], EQL_inner[2], EQL_outer[0], EQL_outer[1], EQL_outer[2]);


	return(0);
}
#endif
	



#ifdef IS_DELTA_J
int main(){
	int j;
	double Delta_J_r_tidal, Delta_J_theta_tidal, Delta_J_phi_tidal;
	double Delta_J_tidal_value[3];
	int nl = GLOBALPAR_nl_res, N_res = GLOBALPAR_N_res;
	int n_res_inner, k_res_inner, m_res_inner;
	int n_res_outer, k_res_outer, m_res_outer;
	double EQL_inner[3], anc_inner[3], J_inner[3];
	double EQL_outer[3], anc_outer[3], J_outer[3];
	double apo_res, peri, incline, mass, spin, mu_outer = GLOBALPAR_mu_outer, radius_outer, guess1, guess2;
	double ra_inner, I_inner, rp_inner, angle_torus, ang_accel, eccentricity_inner;
	double ra_outer, I_outer, rp_outer, eccentricity_outer;

	// printf("Enter radius of outer orbit (if applicable): ");
	// scanf("%lf", &radius_outer);
	// printf("Enter inner apocenter: ");
	// scanf("%lf", &ra_inner);

	// printf("Enter outer pericenter: ");
	// scanf("%lf", &rp_outer);
	// printf("Enter outer inlincation angle (radians): ");
	// scanf("%lf", &I_outer);
	// printf("Enter outer apocenter: ");
	// scanf("%lf", &ra_outer);

	printf("Enter Mass and Spin of SMBH: ");
	scanf("%lg %lg", &mass, &spin);
	printf("Enter J_inner components: ");
	scanf("%lg %lg %lg", &J_inner[0], &J_inner[1], &J_inner[2]);
	printf("Enter J_outer components: ");
	scanf("%lg %lg %lg", &J_outer[0], &J_outer[1], &J_outer[2]);

	CKerr_J2EQL(J_inner, EQL_inner, mass, spin);
	CKerr_EQL2J(EQL_inner, J_inner, mass, spin, anc_inner);

	CKerr_J2EQL(J_outer, EQL_outer, mass, spin);
	CKerr_EQL2J(EQL_outer, J_outer, mass, spin, anc_outer);

	I_inner = anc_inner[0];
	rp_inner = anc_inner[1];
	ra_inner = anc_inner[2];

	I_outer = anc_outer[0];
	rp_outer = anc_outer[1];
	ra_outer = anc_outer[2];


	// printf("Location on torus (in radians): ");
	// scanf("%lg", &angle_torus);

	// printf("Angular acceleration: ");
	// scanf("%lg", &ang_accel);


	// printf("Mode vector for inner orbit: ");
	// scanf("%i %i %i", &n_res_inner, &k_res_inner, &m_res_inner);

	// // printf("Number of resonance terms: ");
	// // scanf("%i", &N_res);

	// printf("Mode vector for outer orbit: ");
	// scanf("%i %i %i", &n_res_outer, &k_res_outer, &m_res_outer);

	eccentricity_inner = (ra_inner - rp_inner)/(ra_inner + rp_inner);
	eccentricity_outer = (ra_outer - rp_outer)/(ra_outer + rp_outer);

	printf("I_inner, rp_inner, ra_inner, eccentricity_inner: %lg %lg %lg %lg \n", I_inner, rp_inner, ra_inner, eccentricity_inner);
	printf("I_outer, rp_outer, ra_outer, eccentricity_outer: %lg %lg %lg %lg \n", I_outer, rp_outer, ra_outer, eccentricity_outer);
	printf("Inner and Outer EQL: %lg %lg %lg, %lg %lg %lg \n", EQL_inner[0], EQL_inner[1], EQL_inner[2], EQL_outer[0], EQL_outer[1], EQL_outer[2]);
	#if 0
	/* Now allocate an array with the apropriate size */
	//J_dot_r = (double*)malloc((size_t)(nl*nmax*kmax*mmax*sizeof(double)));
	//J_dot_theta = (double*)malloc((size_t)(nl*nmax*kmax*mmax*sizeof(double)));
	//J_dot_phi = (double*)malloc((size_t)(nl*nmax*kmax*mmax*sizeof(double)));
	
	//J_dot(nl, nmax, kmax, mmax, apo_res, peri, radius_outer, incline, mass, spin, &J_dot_r, &J_dot_theta, &J_dot_phi);
	// Delta_J_tidal(nl, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, apo_inner, peri_inner, radius_outer, I_inner, apo_outer, peri_outer, I_outer, mass, spin, theta_res_F, Delta_J_tidal_value);
	Delta_J_tidal2(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, radius_outer, I_inner, ra_outer, rp_outer, I_outer, mass, spin, angle_torus, ang_accel, mu_outer, Delta_J_tidal_value);
	printf("Delta_J_r_tidal = %lg \n", Delta_J_tidal_value[0]);
	printf("Delta_J_theta_tidal = %lg \n", Delta_J_tidal_value[1]);
	printf("Delta_J_phi_tidal = %lg \n", Delta_J_tidal_value[2]);
	//for (j=0;j<nl*nmax*kmax*mmax;j++){printf("%2d \t\t %19.12lE \n", j, J_dot_r[j]);}
	#endif
	return(0);
}
#endif

#ifdef IS_DELTA_J_SINGLE
int main(int argc, char **argv){
	int j;
	long i;
	double Delta_J_r_tidal, Delta_J_theta_tidal, Delta_J_phi_tidal;
	double Delta_J_tidal_value[3];
	int nl = GLOBALPAR_nl_res; /* Number of modes */
	int n_res_inner, k_res_inner, m_res_inner;
	int n_res_outer, k_res_outer, m_res_outer;
	int system_label, res_label;
	int N_res = GLOBALPAR_N_res;
	double ra_inner, I_inner, rp_inner;
	double ra_outer, I_outer, rp_outer;
	double Omega_res_inner_r, Omega_res_inner_theta, Omega_res_inner_phi;
	double Omega_res_outer_r, Omega_res_outer_theta, Omega_res_outer_phi;
	double J_res_inner_r, J_res_inner_theta, J_res_inner_phi;
	double J_res_outer_r, J_res_outer_theta, J_res_outer_phi;
	double ratio_Delta_J_J_r, ratio_Delta_J_J_theta, ratio_Delta_J_J_phi;
	double theta_res_F;
	double radius_outer = 0;
	double M = GLOBALPAR_M, astar = GLOBALPAR_astar; //Black hole mass set to 1 for units, BH spin wrt to BH mass = 1
	double ang_accel, mu_outer; //Value of angular acceleration (including body mass)

	/* Inputs to be given in command line */
	//sscanf(argv[1], "%ld", &nl);
	sscanf(argv[1], "%d", &n_res_inner);
	sscanf(argv[2], "%d", &n_res_outer);
	sscanf(argv[3], "%d", &k_res_inner);
	sscanf(argv[4], "%d", &k_res_outer);
	sscanf(argv[5], "%d", &m_res_inner);
	sscanf(argv[6], "%d", &m_res_outer);
	sscanf(argv[7], "%lg", &ra_inner);
	sscanf(argv[8], "%lg", &rp_inner);
	//sscanf(argv[10], "%lg", &radius_outer);
	sscanf(argv[9], "%lg", &I_inner);
	sscanf(argv[10], "%lg", &ra_outer);
	sscanf(argv[11], "%lg", &rp_outer);
	sscanf(argv[12], "%lg", &I_outer);
	//sscanf(argv[15], "%lg", &M);
	//sscanf(argv[16], "%lg", &astar);
	//sscanf(argv[17], "%lg", &theta_res_F);
	sscanf(argv[13], "%lg", &ang_accel);
	sscanf(argv[14], "%lg", &theta_res_F);
	sscanf(argv[15], "%lg", &mu_outer);
	sscanf(argv[16], "%d", &system_label);
	sscanf(argv[17], "%d", &res_label);
	sscanf(argv[18], "%lg", &Omega_res_inner_r);
	sscanf(argv[19], "%lg", &Omega_res_inner_theta);
	sscanf(argv[20], "%lg", &Omega_res_inner_phi);
	sscanf(argv[21], "%lg", &Omega_res_outer_r);
	sscanf(argv[22], "%lg", &Omega_res_outer_theta);
	sscanf(argv[23], "%lg", &Omega_res_outer_phi);
	sscanf(argv[24], "%lg", &J_res_inner_r);
	sscanf(argv[25], "%lg", &J_res_inner_theta);
	sscanf(argv[26], "%lg", &J_res_inner_phi);
	sscanf(argv[27], "%lg", &J_res_outer_r);
	sscanf(argv[28], "%lg", &J_res_outer_theta);
	sscanf(argv[29], "%lg", &J_res_outer_phi);

	//theta_res_F = (double)rand()/(double)RAND_MAX * 2*M_PI; //Random number generator from 0 to 2*pi for resonant angle value

	//printf("system label \t n_inner \t k_inner \t n_outer \t k_outer \t m \t Gamma \t Delta_J_r \t Delta_J_theta \t Delta_J_phi \n------------\n");
	#ifdef DELTA_J_ORIGINAL
	/* make DELTA_J=original: the serial Delta_J_tidal2 (full sum over harmonics -N_res..N_res, inner body only, Gamma as given) and the 27-column row */
	Delta_J_tidal2(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, radius_outer, I_inner, ra_outer, rp_outer, I_outer, M, astar, theta_res_F, ang_accel, mu_outer, Delta_J_tidal_value);
	ratio_Delta_J_J_r = Delta_J_tidal_value[0]/J_res_inner_r;
	ratio_Delta_J_J_theta = Delta_J_tidal_value[1]/J_res_inner_theta;
	ratio_Delta_J_J_phi = Delta_J_tidal_value[2]/J_res_inner_phi;
	printf("%i \t %i \t %i \t %i \t %i \t %i \t %i \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \n", res_label, system_label, n_res_inner, k_res_inner, n_res_outer, k_res_outer, m_res_outer, theta_res_F, ang_accel, Omega_res_inner_r, Omega_res_inner_theta, Omega_res_inner_phi, Omega_res_outer_r, Omega_res_outer_theta, Omega_res_outer_phi, J_res_inner_r, J_res_inner_theta, J_res_inner_phi, J_res_outer_r, J_res_outer_theta, J_res_outer_phi, Delta_J_tidal_value[0], Delta_J_tidal_value[1], Delta_J_tidal_value[2], ratio_Delta_J_J_r, ratio_Delta_J_J_theta, ratio_Delta_J_J_phi);
	#else
	/* Default build: tidal resonance amplitudes (OpenMP, harmonics s = 1..N_res counted twice) -> Gamma stage -> jump of both bodies. */
	/* Columns 0-26 of the row are those of the DELTA_J_ORIGINAL build; appended: 27-29 Delta J of the outer body (per unit outer-body mass), */
	/* 30-32 Delta_J_outer / J_outer, 33 the Gamma source (GLOBALPAR_Gamma_source). Column 8 is the Gamma that was used. */
	/* Nothing else may go to stdout: the step 6 driver reads this one row. On failure the Delta J columns are nan and the reason is on stderr. */
	#ifndef GLOBALPAR_Gamma_source
	#define GLOBALPAR_Gamma_source 0 /* pars.txt without the entry: Gamma as given on the command line */
	#endif
	#ifndef GLOBALPAR_nl_res_extend
	#define GLOBALPAR_nl_res_extend 0 /* pars.txt without the entry: nl_res values of l from max(2, s|m|), the range of Delta_J_tidal2 */
	#endif
	#ifndef GLOBALPAR_Nr_res
	#define GLOBALPAR_Nr_res 42 /* pars.txt without the entries: the 42 x 42 orbit grid written into Delta_J_tidal2 */
	#endif
	#ifndef GLOBALPAR_Nt_res
	#define GLOBALPAR_Nt_res 42
	#endif
	int status, c;
	double mu_inner = GLOBALPAR_mu_inner; /* optional 30th argument; older callers give 29 */
	double Delta_J_outer_value[3], Gamma_parts[3], J_dot_sf_inner[3], J_dot_sf_outer[3];
	double J_res_inner[3], J_res_outer[3];
	double *amp;

	if (argc > 30) sscanf(argv[30], "%lg", &mu_inner);
	J_res_inner[0] = J_res_inner_r; J_res_inner[1] = J_res_inner_theta; J_res_inner[2] = J_res_inner_phi;
	J_res_outer[0] = J_res_outer_r; J_res_outer[1] = J_res_outer_theta; J_res_outer[2] = J_res_outer_phi;

	/* Amplitudes on the Nr_res x Nt_res orbit grid of pars.txt, l range set by nl_res and nl_res_extend; they do not depend on theta_res_F or on Gamma */
	amp = (double*)malloc((size_t)(4 * N_res * sizeof(double)));
	status = amp ? J_dot_tidal_amplitudes_openmp(nl, GLOBALPAR_nl_res_extend, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer, M, astar, GLOBALPAR_Nr_res, GLOBALPAR_Nt_res, amp, NULL, NULL, NULL) : 3;

	/* Gamma stage (Gamma_resonance, Gamma.c): Gamma_source 0 = the Gamma given on the command line (gamma of potential_resonances_*.txt), */
	/* 1 = Eq. (17) of arXiv:2207.07733 with the self-force sum and grid of pars.txt */
	if (status == 0) {
		status = Gamma_resonance(GLOBALPAR_Gamma_source, ang_accel, GLOBALPAR_nl_self, GLOBALPAR_nmax, GLOBALPAR_kmax, GLOBALPAR_mmax, GLOBALPAR_Nr_self, GLOBALPAR_Nt_self, n_res_inner, k_res_inner, n_res_outer, k_res_outer, m_res_inner, J_res_inner, J_res_outer, mu_inner, mu_outer, M, astar, J_dot_sf_inner, J_dot_sf_outer, Gamma_parts);
		if (status == 0) ang_accel = Gamma_parts[2];
	}

	/* The jump, Eq. (38) */
	if (status == 0) status = Delta_J_from_amplitudes(N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, amp, theta_res_F, ang_accel, mu_inner, mu_outer, Delta_J_tidal_value, Delta_J_outer_value);
	if (status != 0) {
		fprintf(stderr, "Delta_J_single: resonance %d of system %d failed (status %d); its Delta J columns are nan\n", res_label, system_label, status);
		for (c = 0; c < 3; c++) {Delta_J_tidal_value[c] = NAN; Delta_J_outer_value[c] = NAN;}
	}
	free((char*)amp);

	ratio_Delta_J_J_r = Delta_J_tidal_value[0]/J_res_inner_r;
	ratio_Delta_J_J_theta = Delta_J_tidal_value[1]/J_res_inner_theta;
	ratio_Delta_J_J_phi = Delta_J_tidal_value[2]/J_res_inner_phi;
	printf("%i \t %i \t %i \t %i \t %i \t %i \t %i \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %lg \t %i \n", res_label, system_label, n_res_inner, k_res_inner, n_res_outer, k_res_outer, m_res_outer, theta_res_F, ang_accel, Omega_res_inner_r, Omega_res_inner_theta, Omega_res_inner_phi, Omega_res_outer_r, Omega_res_outer_theta, Omega_res_outer_phi, J_res_inner_r, J_res_inner_theta, J_res_inner_phi, J_res_outer_r, J_res_outer_theta, J_res_outer_phi, Delta_J_tidal_value[0], Delta_J_tidal_value[1], Delta_J_tidal_value[2], ratio_Delta_J_J_r, ratio_Delta_J_J_theta, ratio_Delta_J_J_phi, Delta_J_outer_value[0], Delta_J_outer_value[1], Delta_J_outer_value[2], Delta_J_outer_value[0]/J_res_outer_r, Delta_J_outer_value[1]/J_res_outer_theta, Delta_J_outer_value[2]/J_res_outer_phi, GLOBALPAR_Gamma_source);
	#endif
	/* for(i = 0; i < MAX_ROW; i++){

		//ang_accel = data[i].data_col5 * data[i].data_col7; 

		Delta_J_tidal2(nl, data[i].data_col9, data[i].data_col11, data[i].data_col10, data[i].data_col12, data[i].data_col8, data[i].data_col8, data[i].data_col21, data[i].data_col20, 0, data[i].data_col19, data[i].data_col24, data[i].data_col23, data[i].data_col22, mass, spin, theta_res_F, data[i].data_col7, data[i].data_col6, Delta_J_tidal_value);
		printf("%i \t %i \t %i \t %i \t %i \t %i \t %i \t %lg \t %lg \t %lg \t %lg \n", i, data[i].data_col1, data[i].data_col9, data[i].data_col10, data[i].data_col11, data[i].data_col12, data[i].data_col8, data[i].data_col7, Delta_J_tidal_value[0], Delta_J_tidal_value[1], Delta_J_tidal_value[2]);

	} */
	// Delta_J_tidal2(nl, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, apo_inner, peri_inner, radius_outer, I_inner, apo_outer, peri_outer, I_outer, mass, spin, theta_res_F, ang_accel, Delta_J_tidal_value);
	// printf("Delta_J_r_tidal = %lg \n", Delta_J_tidal_value[0]);
	// printf("Delta_J_theta_tidal = %lg \n", Delta_J_tidal_value[1]);
	// printf("Delta_J_phi_tidal = %lg \n", Delta_J_tidal_value[2]);
	//free((char*)data);
	return(0);
}
#endif

#ifdef IS_DELTA_J_TIDAL_OMP
/* Delta J of both bodies at one resonance, from the tidal resonance amplitudes (J_dot_tidal_amplitudes_openmp, J_dot.c): */
/* OpenMP over the mode-function calls, harmonics s = 1..N_res counted twice, Eq. (38) of arXiv:2207.07733 applied by */
/* Delta_J_from_amplitudes (Delta_J.c). Unlike the other tidal tools, nl_res, N_res, the orbit grid Nr x Nt and the l range are inputs. */
/* Usage (24 inputs, then the Gamma stage): */
/*   J_inner(3) J_outer(3) n_inner k_inner m_inner n_outer k_outer m_outer theta_res mass spin mu_inner mu_outer */
/*   nl_res N_res Nr Nt nl_res_extend omp_threads veclib_threads */
/* nl_res_extend: 0 = nl_res values of l from max(2, s|m|) for every harmonic s (the range of Delta_J_tidal2), */
/*                1 = carried on to nl_res values from the harmonic's threshold l = max(2, s|m|, s|m + k_inner|, s|m + k_outer|) */
/* followed by EITHER */
/*   Gamma                                    (25 inputs) Gamma supplied, in physical time (1/M^2), e.g. gamma of potential_resonances_*.txt */
/* OR */
/*   nl_self nmax kmax mmax Nr_self Nt_self   (30 inputs) Gamma from Eq. (17) (Gamma_dOmegadJ_selfforce) with this self-force sum and grid */
/* Both choices go through Gamma_resonance (Gamma.c), the one place where Gamma is chosen. */
/* The same inputs can come from stdin instead (no arguments), e.g. DELTA_J_TIDAL_OMP < delta_j.input > delta_j.output */
/* Built with -DAB_TIDAL2 (test_exe/DELTA_J_TIDAL_AB) it also calls the unmodified Delta_J_tidal2 with the same nl_res, N_res, */
/* theta_res, Gamma and mu_outer and prints the differences; Nr = Nt = 42 and nl_res_extend = 0 are then required (the grid and */
/* the l range written into Delta_J_tidal2). */
int main(int argc, char **argv){
	setvbuf(stdout, NULL, _IOLBF, 0);
	int i, s, status;
	int n_res_inner, k_res_inner, m_res_inner;
	int n_res_outer, k_res_outer, m_res_outer;
	int nl, N_res, Nr, Nt, l_extend, omp_threads, veclib_threads;
	int nl_self = 0, nmax = 0, kmax = 0, mmax = 0, Nr_self = 0, Nt_self = 0;
	int Gamma_source = GAMMA_SOURCE_SUPPLIED, n_used = 0, n_tail = 0;
	double J_inner[3], J_outer[3], J_roundtrip[3], EQL_inner[3], EQL_outer[3], anc_inner[3], anc_outer[3];
	double Minv_inner[9], Minv_outer[9], Omega_inner[3], Omega_outer[3];
	double ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer;
	double theta_res_F, mass, spin, mu_inner, mu_outer, Gamma_supplied = NAN, tail[6];
	double Gamma[3], J_dot_sf_inner[3], J_dot_sf_outer[3];
	double J_dot_td_inner[3], J_dot_td_outer[3], Delta_J_inner[3], Delta_J_outer[3];
	double *amp, *omegagw;
	double t0, t1, t2, t3;

	if (argc == 26 || argc == 31){
	// command-line mode
	for (i = 0; i < 3; i++){
		sscanf(argv[1 + i], "%lg", &J_inner[i]);
		sscanf(argv[4 + i], "%lg", &J_outer[i]);
	}
	sscanf(argv[7], "%d", &n_res_inner);
	sscanf(argv[8], "%d", &k_res_inner);
	sscanf(argv[9], "%d", &m_res_inner);
	sscanf(argv[10], "%d", &n_res_outer);
	sscanf(argv[11], "%d", &k_res_outer);
	sscanf(argv[12], "%d", &m_res_outer);
	sscanf(argv[13], "%lg", &theta_res_F);
	sscanf(argv[14], "%lg", &mass);
	sscanf(argv[15], "%lg", &spin);
	sscanf(argv[16], "%lg", &mu_inner);
	sscanf(argv[17], "%lg", &mu_outer);
	sscanf(argv[18], "%d", &nl);
	sscanf(argv[19], "%d", &N_res);
	sscanf(argv[20], "%d", &Nr);
	sscanf(argv[21], "%d", &Nt);
	sscanf(argv[22], "%d", &l_extend);
	sscanf(argv[23], "%d", &omp_threads);
	sscanf(argv[24], "%d", &veclib_threads);
	n_tail = argc - 25;
	for (i = 0; i < n_tail; i++){sscanf(argv[25 + i], "%lg", &tail[i]);}
	}
	else if (argc == 1){
	// stdin mode (works with < file)
		if (scanf("%lf %lf %lf %lf %lf %lf %d %d %d %d %d %d %lf %lf %lf %lf %lf %d %d %d %d %d %d %d",
			&J_inner[0], &J_inner[1], &J_inner[2],
			&J_outer[0], &J_outer[1], &J_outer[2],
			&n_res_inner, &k_res_inner, &m_res_inner,
			&n_res_outer, &k_res_outer, &m_res_outer,
			&theta_res_F, &mass, &spin, &mu_inner, &mu_outer,
			&nl, &N_res, &Nr, &Nt, &l_extend,
			&omp_threads, &veclib_threads) != 24) {

		fprintf(stderr, "Error: expected 24 inputs, then Gamma or the 6 self-force settings\n");
		return 1;
		}
		/* The Gamma stage inputs: 1 number (Gamma) or 6 (nl_self nmax kmax mmax Nr_self Nt_self) */
		while (n_tail < 6 && scanf("%lf", &tail[n_tail]) == 1){n_tail++;}
	}
	else {
		fprintf(stderr, "Error: expected 25 inputs (Gamma supplied) or 30 (Gamma from Eq. (17)), or none to read them from stdin\n");
		fprintf(stderr, "       (nl_res_extend, 0 or 1, comes after Nt and before the two thread counts)\n");
		return 1;
	}

	/* Gamma stage inputs */
	if (n_tail == 1){
		Gamma_source = GAMMA_SOURCE_SUPPLIED;
		Gamma_supplied = tail[0];
	}
	else if (n_tail == 6){
		Gamma_source = GAMMA_SOURCE_EQ17;
		nl_self = (int)tail[0]; nmax = (int)tail[1]; kmax = (int)tail[2]; mmax = (int)tail[3];
		Nr_self = (int)tail[4]; Nt_self = (int)tail[5];
	}
	else {
		fprintf(stderr, "Error: after the 24 inputs give Gamma (1 number) or nl_self nmax kmax mmax Nr_self Nt_self (6 numbers); read %d\n", n_tail);
		return 1;
	}

	/* Check thread inputs */
	if (omp_threads < 1 || veclib_threads < 1) {
		fprintf(stderr, "Error: thread counts must be >= 1\n");
		return 1;
	}

	/* Check the mass ratios and the sum sizes */
	if (!(mu_inner > 0.) || !(mu_outer > 0.)) {
		fprintf(stderr, "Error: mu_inner and mu_outer must be > 0\n");
		return 1;
	}
	if (nl < 1 || N_res < 1 || Nr < 1 || Nt < 1) {
		fprintf(stderr, "Error: nl_res, N_res, Nr and Nt must be >= 1\n");
		return 1;
	}
	if (l_extend != 0 && l_extend != 1) {
		fprintf(stderr, "Error: nl_res_extend must be 0 or 1\n");
		return 1;
	}
	#ifdef AB_TIDAL2
	if (Nr != 42 || Nt != 42 || l_extend != 0) {
		fprintf(stderr, "Error: the A/B against Delta_J_tidal2 needs Nr = Nt = 42 and nl_res_extend = 0, the grid and the l range written into Delta_J_tidal2\n");
		return 1;
	}
	#endif

	/* Set OpenMP thread count */
	omp_set_num_threads(omp_threads);

	/* Set vecLib thread count */
	#ifdef __APPLE__
	char veclib_threads_str[16];
	snprintf(veclib_threads_str, sizeof(veclib_threads_str), "%d", veclib_threads);
	setenv("VECLIB_MAXIMUM_THREADS", veclib_threads_str, 1);
	#endif

	/* Orbit data, converted as in the tidal J_dot tools: J -> EQL -> (I, rp, ra). J_inner and J_outer keep the input values */
	for (i = 0; i < 3; i++){J_roundtrip[i] = J_inner[i];}
	CKerr_J2EQL(J_roundtrip, EQL_inner, mass, spin);
	CKerr_EQL2J(EQL_inner, J_roundtrip, mass, spin, anc_inner);
	CKerr_Minverse(J_roundtrip, Minv_inner, mass, spin);
	CKerr_Minv2Omega(Minv_inner, Omega_inner);

	for (i = 0; i < 3; i++){J_roundtrip[i] = J_outer[i];}
	CKerr_J2EQL(J_roundtrip, EQL_outer, mass, spin);
	CKerr_EQL2J(EQL_outer, J_roundtrip, mass, spin, anc_outer);
	CKerr_Minverse(J_roundtrip, Minv_outer, mass, spin);
	CKerr_Minv2Omega(Minv_outer, Omega_outer);

	I_inner = anc_inner[0];
	rp_inner = anc_inner[1];
	ra_inner = anc_inner[2];

	I_outer = anc_outer[0];
	rp_outer = anc_outer[1];
	ra_outer = anc_outer[2];

	double Delta_omega = (n_res_outer * Omega_outer[0] + k_res_outer * Omega_outer[1] + m_res_outer * Omega_outer[2]) - (n_res_inner * Omega_inner[0] + k_res_inner * Omega_inner[1] + m_res_inner * Omega_inner[2]);

	printf("SMBH M: %lg spin: %lg \n", mass, spin);
	printf("Resonance modes (n,k,m): inner: (%i, %i, %i) outer: (%i, %i, %i) \n", n_res_inner, k_res_inner, m_res_inner, n_res_outer, k_res_outer, m_res_outer);
	printf("Resonance (Jr, Jtheta, Jphi): inner: (%.17g, %.17g, %.17g) outer: (%.17g, %.17g, %.17g)\n", J_inner[0], J_inner[1], J_inner[2], J_outer[0], J_outer[1], J_outer[2]);
	printf("Resonance (Omegar, Omegatheta, Omegaphi): inner: (%12.5le, %12.5le, %12.5le) outer: (%12.5le, %12.5le, %12.5le)\n", Omega_inner[0], Omega_inner[1], Omega_inner[2], Omega_outer[0], Omega_outer[1], Omega_outer[2]);
	printf("Resonance condition (omega_outer - omega_inner) = %12.5le \n", Delta_omega);
	printf("I_inner, rp_inner, ra_inner, eccen_inner: %.17g %.17g %.17g %lg \n", I_inner, rp_inner, ra_inner, (ra_inner - rp_inner) / (ra_inner + rp_inner));
	printf("I_outer, rp_outer, ra_outer, eccen_outer: %.17g %.17g %.17g %lg \n", I_outer, rp_outer, ra_outer, (ra_outer - rp_outer) / (ra_outer + rp_outer));
	printf("Mass ratios: mu_inner = %.15g, mu_outer = %.15g \n", mu_inner, mu_outer);
	printf("Tidal sum: nl_res = %d, N_res = %d, orbit grid Nr x Nt = %d x %d, theta_res = %.17g \n", nl, N_res, Nr, Nt, theta_res_F);
	printf("l range: nl_res_extend = %d (%s) \n", l_extend, l_extend ? "nl_res values of l from each harmonic's threshold l, and every l below it" : "nl_res values of l from max(2, s|m|)");

	#pragma omp parallel
	{
		#pragma omp single
		{
			printf("Threads available: %d\n", omp_get_num_threads());
		}
	}

	/* Amplitudes: all of the Teukolsky work; they do not depend on theta_res or on Gamma */
	amp = (double*)malloc((size_t)(4 * N_res * sizeof(double)));
	omegagw = (double*)malloc((size_t)(2 * N_res * sizeof(double)));
	if (!amp || !omegagw) {
		fprintf(stderr, "Error: memory allocation failed\n");
		return 1;
	}

	t0 = omp_get_wtime();
	status = J_dot_tidal_amplitudes_openmp(nl, l_extend, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, I_inner, ra_outer, rp_outer, I_outer, mass, spin, Nr, Nt, amp, NULL, omegagw, &n_used);
	t1 = omp_get_wtime();
	if (status != 0) {
		fprintf(stderr, "Error: J_dot_tidal_amplitudes_openmp returned %d\n", status);
		return 1;
	}

	printf("Amplitudes: %d of %d harmonics summed (the rest are zero), time = %.3f s \n", n_used, N_res, t1 - t0);
	printf("s \t omega_inner \t omega_outer \t frequency mismatch \t R1_inner \t R2_inner \t R1_outer \t R2_outer \t first l \t last l \n------------\n");
	for (s = 1; s <= N_res; s++){
		double om_in = omegagw[2 * (s - 1)], om_out = omegagw[2 * (s - 1) + 1];
		double om_sum = fabs(om_in) + fabs(om_out);
		/* l range of the harmonic as J_dot_tidal_amplitudes_openmp sets it (meaningful for the harmonics that were summed) */
		int l_first = abs(s * m_res_inner) < 2 ? 2 : abs(s * m_res_inner);
		int l_last = l_first + J_dot_tidal_nl_harmonic(nl, l_extend, s, k_res_inner, k_res_outer, m_res_inner) - 1;
		printf("%i \t %.17g \t %.17g \t %.3e \t %.17g \t %.17g \t %.17g \t %.17g \t %i \t %i \n", s, om_in, om_out, om_sum > 0. ? 2. * fabs(om_in - om_out) / om_sum : 0., amp[4 * (s - 1)], amp[4 * (s - 1) + 1], amp[4 * (s - 1) + 2], amp[4 * (s - 1) + 3], l_first, l_last);
	}

	/* Gamma stage: the one place where the Gamma of the jump is chosen (Gamma_resonance, Gamma.c) */
	t2 = omp_get_wtime();
	status = Gamma_resonance(Gamma_source, Gamma_supplied, nl_self, nmax, kmax, mmax, Nr_self, Nt_self, n_res_inner, k_res_inner, n_res_outer, k_res_outer, m_res_inner, J_inner, J_outer, mu_inner, mu_outer, mass, spin, J_dot_sf_inner, J_dot_sf_outer, Gamma);
	t3 = omp_get_wtime();
	if (status != 0) {
		fprintf(stderr, "Error: Gamma_resonance returned %d\n", status);
		return 1;
	}
	if (Gamma_source == GAMMA_SOURCE_SUPPLIED){
		printf("Gamma source: supplied \n");
	}
	else {
		printf("Gamma source: Eq. (17), self-force sum nl_self/nmax/kmax/mmax = %d/%d/%d/%d on a %d x %d grid, time = %.3f s \n", nl_self, nmax, kmax, mmax, Nr_self, Nt_self, t3 - t2);
		printf("J_dot_inner_sf: %.15g %.15g %.15g \n", J_dot_sf_inner[0], J_dot_sf_inner[1], J_dot_sf_inner[2]);
		printf("J_dot_outer_sf: %.15g %.15g %.15g \n", J_dot_sf_outer[0], J_dot_sf_outer[1], J_dot_sf_outer[2]);
		printf("Gamma_inner (N_inner.Omega_dot_inner) = %.10e \n", Gamma[0]);
		printf("Gamma_outer (N_outer.Omega_dot_outer) = %.10e \n", Gamma[1]);
	}
	printf("Gamma (outer - inner) = %.17g \n", Gamma[2]);

	/* Tidal J_dot at theta_res from the same amplitudes (compare with J2J_DOT_TIDAL_SINGLE_OMP) */
	J_dot_tidal_from_amplitudes(N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, amp, theta_res_F, mu_inner, mu_outer, J_dot_td_inner, J_dot_td_outer);
	printf("J_dot_r_tidal_inner = %.15g \n", J_dot_td_inner[0]);
	printf("J_dot_theta_tidal_inner = %.15g \n", J_dot_td_inner[1]);
	printf("J_dot_phi_tidal_inner = %.15g \n", J_dot_td_inner[2]);
	printf("J_dot_r_tidal_outer = %.15g \n", J_dot_td_outer[0]);
	printf("J_dot_theta_tidal_outer = %.15g \n", J_dot_td_outer[1]);
	printf("J_dot_phi_tidal_outer = %.15g \n", J_dot_td_outer[2]);

	/* The jump, Eq. (38) */
	status = Delta_J_from_amplitudes(N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, amp, theta_res_F, Gamma[2], mu_inner, mu_outer, Delta_J_inner, Delta_J_outer);
	if (status != 0) {
		fprintf(stderr, "Error: Delta_J_from_amplitudes returned %d\n", status);
		return 1;
	}
	printf("Delta_J_inner (r, theta, phi) = %.17g %.17g %.17g \n", Delta_J_inner[0], Delta_J_inner[1], Delta_J_inner[2]);
	printf("Delta_J_outer (r, theta, phi) = %.17g %.17g %.17g \n", Delta_J_outer[0], Delta_J_outer[1], Delta_J_outer[2]);
	printf("Delta_J_inner / J_inner = %.6e %.6e %.6e \n", Delta_J_inner[0] / J_inner[0], Delta_J_inner[1] / J_inner[1], Delta_J_inner[2] / J_inner[2]);
	printf("Delta_J_outer / J_outer = %.6e %.6e %.6e \n", Delta_J_outer[0] / J_outer[0], Delta_J_outer[1] / J_outer[1], Delta_J_outer[2] / J_outer[2]);

	#ifdef AB_TIDAL2
	/* A/B: the unmodified Delta_J_tidal2 (serial, full sum s = -N_res..N_res, inner body only) on the same orbits, */
	/* nl_res, N_res, 42 x 42 grid, theta_res, Gamma and mu_outer */
	double Delta_J_old[3], t4, t5;
	t4 = omp_get_wtime();
	Delta_J_tidal2(nl, N_res, n_res_inner, n_res_outer, k_res_inner, k_res_outer, m_res_inner, m_res_outer, ra_inner, rp_inner, 0., I_inner, ra_outer, rp_outer, I_outer, mass, spin, theta_res_F, Gamma[2], mu_outer, Delta_J_old);
	t5 = omp_get_wtime();
	printf("A/B against Delta_J_tidal2 (same nl_res, N_res, 42 x 42 grid, theta_res, Gamma, mu_outer): \n");
	printf("Delta_J_tidal2 (r, theta, phi) = %.17g %.17g %.17g \n", Delta_J_old[0], Delta_J_old[1], Delta_J_old[2]);
	printf("Delta_J_inner  (r, theta, phi) = %.17g %.17g %.17g \n", Delta_J_inner[0], Delta_J_inner[1], Delta_J_inner[2]);
	printf("new - old (absolute)   = %.3e %.3e %.3e \n", Delta_J_inner[0] - Delta_J_old[0], Delta_J_inner[1] - Delta_J_old[1], Delta_J_inner[2] - Delta_J_old[2]);
	printf("|new - old| / |old|    =");
	for (i = 0; i < 3; i++){
		if (Delta_J_old[i] != 0.) printf(" %.3e", fabs(Delta_J_inner[i] - Delta_J_old[i]) / fabs(Delta_J_old[i]));
		else printf(" (old = 0)");
	}
	printf(" \n");
	printf("Time: Delta_J_tidal2 = %.3f s, new amplitudes = %.3f s \n", t5 - t4, t1 - t0);
	#endif

	free((char*)amp);
	free((char*)omegagw);
	return(0);
}
#endif

#ifdef IS_DELTA_OMEGA
int main(){

	int n_inner, k_inner, m_inner;
	int n_outer, k_outer;
	double value;

	n_inner=1;
	k_inner=2;
	m_inner=-3;

	n_outer = 1;
	k_outer = 1;

	value = ra_rp_I2Omega_generic(n_inner, k_inner, m_inner, n_outer, k_outer, 6, 3, 0.1, 20, 0, 0, 0.9, 1.0);
	printf("%lg \n", value);
	return(0);
}
#endif

#if IS_RK4_J_DOT
/* LEGACY (outdated; no Makefile target): serial RK4 (rk4_J2Jdot in J2J_dot.c) built on the serial J_dot_selfforce. */
/* It reads mu_body but does not use it, so its time is mu_body * t. The pipeline uses IS_RK4_J_DOT_start and */
/* IS_RK4_J_DOT_restart (below), which advance physical time. */
int main(int argc, char **argv)
{
	//double h=100, t, t0 = 1.; //Steps and initial start time
	double *J_r_final, *J_theta_final, *J_phi_final, *t;
	double J_r_ini, J_theta_ini, J_phi_ini, t0;
	double mu_body, M = GLOBALPAR_M, astar = GLOBALPAR_astar; //Mass of body and BH parameters
	long n; //Number of time steps
	long label; //System label from data file
	char sys_type[100]; //Inner or outer body label
	

	/* Inputs to be given in command line */
	/* Initial action variables (J_i), initial starting time (t0), number of steps (n), mass ratio of orbiting body, system label, and system type */
	sscanf(argv[1], "%lg", &J_r_ini);
	sscanf(argv[2], "%lg", &J_theta_ini);
	sscanf(argv[3], "%lg", &J_phi_ini);
	sscanf(argv[4], "%lg", &t0);
	sscanf(argv[5], "%ld", &n);
	sscanf(argv[6], "%lg", &mu_body);
	sscanf(argv[7], "%ld", &label);
	sscanf(argv[8], "%s", &sys_type);

	printf("Total number of arguments is %ld \n", argc);
	printf("Number of time steps is n = %ld \n", n);
	printf("Initial time is t0 = %lg \n", t0);
	printf("Mass ratio of the inspiral body = %lg \n", mu_body);
	printf("Mass and spin of central BH are = %lg %lg \n", M, astar);
	printf("Inital Js are: %lg %lg %lg\n", J_r_ini, J_theta_ini, J_phi_ini);
	printf("System label and type are: %ld %s \n", label, sys_type);

	
	J_r_final = (double *)malloc(sizeof(double) * n);
	J_theta_final = (double *)malloc(sizeof(double) * n);
	J_phi_final = (double *)malloc(sizeof(double) * n);

	/* Define time step array, starts at inital time (input) */
    t = (double *)malloc(sizeof(double) * (n));
    t[0] = t0;
	

	/* Make a .txt file with the date in the name or values of J_i_ini */
	char *filename[50];
	//struct tm *timenow;

	//time_t now = time(NULL);
	//timenow = gmtime(&now);

	//strftime(filename, sizeof(filename), "outputs_data/J_evolv_testrun_%Y-%m-%d_%H:%M:%S.txt", timenow);
	//sprintf(filename, "outputs_data/J_evolve_%ld.txt", label);
	sprintf(filename, "outputs_data/J_evolve_%s_%ld.txt", sys_type, label);
	

	FILE *fptr = fopen(filename,"w");


	rk4_J2Jdot(t, n, J_r_ini, J_theta_ini, J_phi_ini, J_r_final, J_theta_final, J_phi_final, fptr, mu_body, M, astar);
	
	fclose(fptr);
		 
 
	//printf("t \t J_r \t J_theta \t J_phi \n------------\n");
	/* for (i = 0; i < n; i++) {
		t = t0 + h * i;
		printf("%i \t %g \t %e \t %e \t %e\n", i, t, J_r_final[i], J_theta_final[i], J_phi_final[i]);
	} */
 
 	free((char*)J_r_final);
 	free((char*)J_theta_final);
	free((char*)J_phi_final);
	free((char*)t);
	return(0);

}
#endif

#if IS_RK4_J_DOT_start
int main(int argc, char **argv)
{
	//double h=100, t, t0 = 1.; //Steps and initial start time
	double *J_r_final, *J_theta_final, *J_phi_final, *t;
	double J_r_ini, J_theta_ini, J_phi_ini, t0;
	double mu_body, M = GLOBALPAR_M, astar = GLOBALPAR_astar; //Mass of body and BH parameters
	int n, i_start; //Number of time steps
	long label; //System label from data file
	char sys_type[100]; //Inner or outer body label
	int RESTART = 1; //Start from the beginning
	

	/* Inputs to be given in command line */
	/* Initial action variables (J_i), initial starting time (t0), number of steps (n), mass ratio of orbiting body, system label, and system type */
	sscanf(argv[1], "%lg", &J_r_ini);
	sscanf(argv[2], "%lg", &J_theta_ini);
	sscanf(argv[3], "%lg", &J_phi_ini);
	sscanf(argv[4], "%lg", &t0);
	sscanf(argv[5], "%i", &n);
	sscanf(argv[6], "%lg", &mu_body);
	sscanf(argv[7], "%ld", &label);
	sscanf(argv[8], "%s", &sys_type);
	sscanf(argv[9], "%i", &i_start);

	printf("Total number of arguments is %d \n", argc);
	printf("Number of time steps is n = %d \n", n);
	printf("Initial time is t0 = %lg \n", t0);
	printf("Mass ratio of the inspiral body = %lg \n", mu_body);
	printf("Mass and spin of central BH are = %lg %lg \n", M, astar);
	printf("Inital Js are: %lg %lg %lg\n", J_r_ini, J_theta_ini, J_phi_ini);
	printf("System label and type are: %ld %s \n", label, sys_type);

	
	J_r_final = (double *)malloc(sizeof(double) * n);
	J_theta_final = (double *)malloc(sizeof(double) * n);
	J_phi_final = (double *)malloc(sizeof(double) * n);

	/* Define time step array, starts at inital time (input) */
    t = (double *)malloc(sizeof(double) * (n));
    // t[0] = t0;


	// rk4_J2Jdot_restart(t0, t, i_start, n, J_r_ini, J_theta_ini, J_phi_ini, J_r_final, J_theta_final, J_phi_final, RESTART, mu_body, M, astar);
	rk4_J2Jdot_restart_openmp(t0, t, i_start, n, J_r_ini, J_theta_ini, J_phi_ini, J_r_final, J_theta_final, J_phi_final, RESTART, mu_body, GLOBALPAR_Nr_self, GLOBALPAR_Nt_self, M, astar);
	
		 
 
	//printf("t \t J_r \t J_theta \t J_phi \n------------\n");
	/* for (i = 0; i < n; i++) {
		t = t0 + h * i;
		printf("%i \t %g \t %e \t %e \t %e\n", i, t, J_r_final[i], J_theta_final[i], J_phi_final[i]);
	} */
 
 	free((char*)J_r_final);
 	free((char*)J_theta_final);
	free((char*)J_phi_final);
	free((char*)t);
	return(0);

}
#endif

#if IS_RK4_J_DOT_restart
int main(int argc, char **argv)
{
	//double h=100, t, t0 = 1.; //Steps and initial start time
	double *J_r_final, *J_theta_final, *J_phi_final, *t;
	double J_r_ini, J_theta_ini, J_phi_ini, t_start;
	double mu_body, M = GLOBALPAR_M, astar = GLOBALPAR_astar; //Mass of body and BH parameters
	int n, i_start; //Number of time steps
	long label; //System label from data file
	char sys_type[100]; //Inner or outer body label
	int RESTART = 0; // Restart from intermediate time step
	

	/* Inputs to be given in command line */
	/* Initial action variables (J_i), initial starting time (t0), number of steps (n), mass ratio of orbiting body, system label, and system type */
	sscanf(argv[1], "%lg", &J_r_ini);
	sscanf(argv[2], "%lg", &J_theta_ini);
	sscanf(argv[3], "%lg", &J_phi_ini);
	sscanf(argv[4], "%lg", &t_start);
	sscanf(argv[5], "%i", &n);
	sscanf(argv[6], "%lg", &mu_body);
	sscanf(argv[7], "%ld", &label);
	sscanf(argv[8], "%s", &sys_type);
	sscanf(argv[9], "%i", &i_start);

	// printf("Total number of arguments is %ld \n", argc);
	// printf("Number of time steps is n = %ld \n", n);
	// printf("Initial time is t0 = %lg \n", t0);
	// printf("Mass ratio of the inspiral body = %lg \n", mu_body);
	// printf("Mass and spin of central BH are = %lg %lg \n", M, astar);
	// printf("Inital Js are: %lg %lg %lg\n", J_r_ini, J_theta_ini, J_phi_ini);
	// printf("System label and type are: %ld %s \n", label, sys_type);

	
	J_r_final = (double *)malloc(sizeof(double) * n);
	J_theta_final = (double *)malloc(sizeof(double) * n);
	J_phi_final = (double *)malloc(sizeof(double) * n);

	/* Define time step array, starts at inital time (input) */
    t = (double *)malloc(sizeof(double) * (n));
    // t[0] = t0;

	// printf("\n");
	// rk4_J2Jdot_restart(t_start, t, i_start, n, J_r_ini, J_theta_ini, J_phi_ini, J_r_final, J_theta_final, J_phi_final, RESTART, mu_body, M, astar);
	rk4_J2Jdot_restart_openmp(t_start, t, i_start, n, J_r_ini, J_theta_ini, J_phi_ini, J_r_final, J_theta_final, J_phi_final, RESTART, mu_body, GLOBALPAR_Nr_self, GLOBALPAR_Nt_self, M, astar);
		 
 
	//printf("t \t J_r \t J_theta \t J_phi \n------------\n");
	/* for (i = 0; i < n; i++) {
		t = t0 + h * i;
		printf("%i \t %g \t %e \t %e \t %e\n", i, t, J_r_final[i], J_theta_final[i], J_phi_final[i]);
	} */
 
 	free((char*)J_r_final);
 	free((char*)J_theta_final);
	free((char*)J_phi_final);
	free((char*)t);
	return(0);

}
#endif

#if IS_DELTA_EQL
int main(int argc, char **argv)
{
	int i, j, k;
	double Delta_J_r, Delta_J_theta, Delta_J_phi, Delta_J[3], Delta_EQL[3];
	double J_r_res, J_theta_res, J_phi_res, J_res[3];
	double EQL_res[3], anc_res[3], Minv_res[9], M_res[9], Ident[9];
	double J_postres[3], EQL_postres[3], anc_postres[3];
	double M, astar; //Mass of body and BH parameters
	

	/* Inputs to be given in command line */
	/* Initial changes in action variables crossing tidal resonance action variables (Delta_J_i), 
	action variables at resonance (J_i_res), 
	mass and spin of central BH */
	// sscanf(argv[1], "%lg", &Delta_J_r);
	// sscanf(argv[2], "%lg", &Delta_J_theta);
	// sscanf(argv[3], "%lg", &Delta_J_phi);
	// sscanf(argv[4], "%lg", &J_r_res);
	// sscanf(argv[5], "%lg", &J_theta_res);
	// sscanf(argv[6], "%lg", &J_phi_res);
	// sscanf(argv[7], "%lg", &M);
	// sscanf(argv[8], "%lg", &astar);

	if (argc == 9){
    	// command-line mode
   		sscanf(argv[1], "%lg", &Delta_J_r);
		sscanf(argv[2], "%lg", &Delta_J_theta);
		sscanf(argv[3], "%lg", &Delta_J_phi);
		sscanf(argv[4], "%lg", &J_r_res);
		sscanf(argv[5], "%lg", &J_theta_res);
		sscanf(argv[6], "%lg", &J_phi_res);
		sscanf(argv[7], "%lg", &M);
		sscanf(argv[8], "%lg", &astar);
	} 
	else {
    	// stdin mode (works with < file or typing)
    if (scanf("%lf %lf %lf %lf %lf %lf %lf %lf", &Delta_J_r, &Delta_J_theta, &Delta_J_phi, &J_r_res, &J_theta_res, &J_phi_res, &M, &astar) != 8) {
        fprintf(stderr, "Error: need 8 numbers\n");
        return 1;
    	}
	}

	J_res[0] = J_r_res;
	J_res[1] = J_theta_res;
	J_res[2] = J_phi_res;

	CKerr_J2EQL(J_res, EQL_res, M, astar);
	CKerr_EQL2J(EQL_res, J_res, M, astar, anc_res);

	printf("At resonance: \n");
	printf("J_r = %lg, J_theta = %lg, J_phi = %lg \n", J_res[0], J_res[1], J_res[2]);
	printf("E = %lg, Q = %lg, L = %lg \n", EQL_res[0], EQL_res[1], EQL_res[2]);
	printf("apo = %lg, peri = %lg, inc = %lg \n", anc_res[2], anc_res[1], anc_res[0]);

	CKerr_Minverse(J_res, Minv_res, M, astar);

	/* From kerrphase.c */
	invertMatrix(Minv_res, M_res);


	/* Test that M and Minv are inverses */
	for (int i = 0; i < 3; i++) {
    	for (int j = 0; j < 3; j++) {
        	Ident[i * 3 + j] = 0.0;   // reset accumulator
        	for (int k = 0; k < 3; k++) {
            	Ident[i * 3 + j] += Minv_res[i * 3 + k] * M_res[k * 3 + j];
        	}
    	}
	}

	for (int i = 0; i < 9; i++)
	{
		printf("Minv_res[%d] = %12.5le \n", i, Minv_res[i]);
	}

	for (int i = 0; i < 9; i++)
	{
		printf("M_res[%d] = %12.5le \n", i, M_res[i]);
	}
	
	for (int i = 0; i < 9; i++)
	{
		printf("Minv.M = Ident[%d] = %12.5le \n", i, Ident[i]);
	}
	

	Delta_EQL[0] = M_res[0] * Delta_J_r + M_res[3] * Delta_J_theta + M_res[6] * Delta_J_phi;
	Delta_EQL[1] = M_res[1] * Delta_J_r + M_res[4] * Delta_J_theta + M_res[7] * Delta_J_phi;
	Delta_EQL[2] = M_res[2] * Delta_J_r + M_res[5] * Delta_J_theta + M_res[8] * Delta_J_phi;

	printf("Delta_EQL = %12.5le %12.5le %12.5le \n", Delta_EQL[0], Delta_EQL[1], Delta_EQL[2]);

	printf("After resonance: \n");
	for (int i = 0; i < 3; i++)
	{
		EQL_postres[i] = EQL_res[i] + Delta_EQL[i];
	}
	
	CKerr_EQL2J(EQL_postres, J_postres, M, astar, anc_postres);

	printf("J_r = %lg, J_theta = %lg, J_phi = %lg \n", J_postres[0], J_postres[1], J_postres[2]);
	printf("E = %lg, Q = %lg, L = %lg \n", EQL_postres[0], EQL_postres[1], EQL_postres[2]);
	printf("apo = %lg, peri = %lg, inc = %lg \n", anc_postres[2], anc_postres[1], anc_postres[0]);

	return(0);

}
#endif

#ifdef IS_GAMMA_EQ17
/* Computes Gamma from Eq. (17) of arXiv:2207.07733 using dOmega/dJ from the contour integrals (kerrphase.c) */
/* mu_inner, mu_outer = (body mass)/M, like the entries of pars.txt. They go into the self-force of each body, so the J_dots printed here */
/* are d(J/mu_body)/dt and the Gammas are in physical time (units of 1/M^2), like gamma in potential_resonances_*.txt: */
/* gamma = Gamma_outer - Gamma_inner, with Gamma_inner proportional to mu_inner and Gamma_outer to mu_outer */
/* Usage: J_inner(3) J_outer(3) n_inner k_inner n_outer k_outer m mass spin mu_inner mu_outer nl nmax kmax mmax Nr Nt omp_threads veclib_threads [J_dot_inner(3) J_dot_outer(3)] */
/* If the 6 optional J_dots are given, the self-force calculation is skipped and they are used as given: they must already include the */
/* mass ratios (as this tool and J2J_DOT_SF_OMP print them), and mu_inner, mu_outer are then not used */
/* The same inputs can come from stdin instead (no arguments), e.g. GAMMA_EQ17 < gamma.input > gamma.output */
int main(int argc, char **argv){
	setvbuf(stdout, NULL, _IOLBF, 0);
	int i, k, b;
	int n_inner, k_inner, n_outer, k_outer, m_res;
	int nl_self, nmax, kmax, mmax, Nr, Nt, omp_threads, veclib_threads;
	int have_J_dots = 0;
	double J_inner[3], J_outer[3], J_dot_inner[3], J_dot_outer[3];
	double mass, spin, mu_inner, mu_outer;
	double Gamma[3], dOmega_dJ_inner[9], dOmega_dJ_outer[9];
	double t0, t1, t2;

	if (argc == 24 || argc == 30){
	// command-line mode
	for (i = 0; i < 3; i++){
		sscanf(argv[1 + i], "%lg", &J_inner[i]);
		sscanf(argv[4 + i], "%lg", &J_outer[i]);
	}
	sscanf(argv[7], "%d", &n_inner);
	sscanf(argv[8], "%d", &k_inner);
	sscanf(argv[9], "%d", &n_outer);
	sscanf(argv[10], "%d", &k_outer);
	sscanf(argv[11], "%d", &m_res);
	sscanf(argv[12], "%lg", &mass);
	sscanf(argv[13], "%lg", &spin);
	sscanf(argv[14], "%lg", &mu_inner);
	sscanf(argv[15], "%lg", &mu_outer);
	sscanf(argv[16], "%d", &nl_self);
	sscanf(argv[17], "%d", &nmax);
	sscanf(argv[18], "%d", &kmax);
	sscanf(argv[19], "%d", &mmax);
	sscanf(argv[20], "%d", &Nr);
	sscanf(argv[21], "%d", &Nt);
	sscanf(argv[22], "%d", &omp_threads);
	sscanf(argv[23], "%d", &veclib_threads);
	if (argc == 30){
		have_J_dots = 1;
		for (i = 0; i < 3; i++){
			sscanf(argv[24 + i], "%lg", &J_dot_inner[i]);
			sscanf(argv[27 + i], "%lg", &J_dot_outer[i]);
		}
	}
	}
	else if (argc == 1){
	// stdin mode (works with < file)
		if (scanf("%lf %lf %lf %lf %lf %lf %d %d %d %d %d %lf %lf %lf %lf %d %d %d %d %d %d %d %d",
			&J_inner[0], &J_inner[1], &J_inner[2],
			&J_outer[0], &J_outer[1], &J_outer[2],
			&n_inner, &k_inner, &n_outer, &k_outer, &m_res,
			&mass, &spin, &mu_inner, &mu_outer,
			&nl_self, &nmax, &kmax, &mmax, &Nr, &Nt,
			&omp_threads, &veclib_threads) != 23) {

		fprintf(stderr, "Error: expected 23 inputs (or 29 with J_dots)\n");
		return 1;
		}
		/* Optional 6 J_dots after the 23 inputs; end of file means none were given */
		int n_J_dots = scanf("%lf %lf %lf %lf %lf %lf",
			&J_dot_inner[0], &J_dot_inner[1], &J_dot_inner[2],
			&J_dot_outer[0], &J_dot_outer[1], &J_dot_outer[2]);
		if (n_J_dots == 6) have_J_dots = 1;
		else if (n_J_dots != EOF) {
			fprintf(stderr, "Error: expected 6 J_dots after the 23 inputs, read %d\n", n_J_dots);
			return 1;
		}
	}
	else {
		fprintf(stderr, "Error: expected 23 inputs (or 29 with J_dots), or none to read them from stdin\n");
		return 1;
	}

	/* Check thread inputs */
	if (omp_threads < 1 || veclib_threads < 1) {
		fprintf(stderr, "Error: thread counts must be >= 1\n");
		return 1;
	}

	/* Check the mass ratios */
	if (!(mu_inner > 0.) || !(mu_outer > 0.)) {
		fprintf(stderr, "Error: mu_inner and mu_outer must be > 0\n");
		return 1;
	}

	/* Set OpenMP thread count */
	omp_set_num_threads(omp_threads);

	/* Set vecLib thread count */
	#ifdef __APPLE__
	char veclib_threads_str[16];
	snprintf(veclib_threads_str, sizeof(veclib_threads_str), "%d", veclib_threads);
	setenv("VECLIB_MAXIMUM_THREADS", veclib_threads_str, 1);
	#endif

	printf("Mode vector (n,k,m)_inner = (%d, %d, %d), (n,k,m)_outer = (%d, %d, %d) \n", n_inner, k_inner, m_res, n_outer, k_outer, m_res);
	if (have_J_dots){printf("J_dots supplied: used as given, they must already include the mass ratios (mu_inner, mu_outer are not applied) \n");}
	else {printf("Mass ratios (applied in the self-force): mu_inner = %.15g, mu_outer = %.15g \n", mu_inner, mu_outer);}

	t0 = omp_get_wtime();
	if (have_J_dots){
		/* J_dots supplied: skip the self-force. They are d(J/mu_body)/dt as given, so the mass ratios are not applied again */
		t1 = omp_get_wtime();
		Gamma_dOmegadJ(n_inner, k_inner, n_outer, k_outer, m_res, J_inner, J_outer, J_dot_inner, J_dot_outer, mass, spin, Gamma);
	}
	else {
		/* The mass ratios go into the self-force of each body: J_dot_inner ~ mu_inner, J_dot_outer ~ mu_outer */
		Gamma_dOmegadJ_selfforce(nl_self, nmax, kmax, mmax, Nr, Nt, n_inner, k_inner, n_outer, k_outer, m_res, J_inner, J_outer, mu_inner, mu_outer, mass, spin, J_dot_inner, J_dot_outer, Gamma);
	}
	t2 = omp_get_wtime();

	J2dOmega_dJ(J_inner, mass, spin, dOmega_dJ_inner);
	J2dOmega_dJ(J_outer, mass, spin, dOmega_dJ_outer);
	printf("dOmega_dJ_inner (rows Omega_r, Omega_theta, Omega_phi; columns J_r, J_theta, J_phi): \n");
	for (i = 0; i < 3; i++){printf("  %.10e %.10e %.10e \n", dOmega_dJ_inner[3 * i], dOmega_dJ_inner[3 * i + 1], dOmega_dJ_inner[3 * i + 2]);}
	printf("dOmega_dJ_outer: \n");
	for (i = 0; i < 3; i++){printf("  %.10e %.10e %.10e \n", dOmega_dJ_outer[3 * i], dOmega_dJ_outer[3 * i + 1], dOmega_dJ_outer[3 * i + 2]);}

	printf("J_dot_inner_sf: %.15g %.15g %.15g \n", J_dot_inner[0], J_dot_inner[1], J_dot_inner[2]);
	printf("J_dot_outer_sf: %.15g %.15g %.15g \n", J_dot_outer[0], J_dot_outer[1], J_dot_outer[2]);
	if (have_J_dots){printf("Time: Eq. (17) = %.3f s (J_dots supplied) \n", t2 - t1);}
	else {printf("Time: self-force + Eq. (17) = %.3f s \n", t2 - t0);}

	printf("Gamma_inner (N_inner.Omega_dot_inner) = %.10e \n", Gamma[0]);
	printf("Gamma_outer (N_outer.Omega_dot_outer) = %.10e \n", Gamma[1]);
	printf("Gamma (outer - inner) = %.10e \n", Gamma[2]);

	/* Diagnostic: same Gamma from finite differences of Omega(J) (CKerr_Minverse) along J +/- J_dot*dt, using the same J_dots */
	double *J_body[2] = {J_inner, J_outer}, *J_dot_body[2] = {J_dot_inner, J_dot_outer};
	int n_body[2] = {n_inner, n_outer}, k_body[2] = {k_inner, k_outer};
	double Gamma_fd[2], dt, J_plus[3], J_minus[3], Minv_plus[9], Minv_minus[9], Omega_plus[3], Omega_minus[3];
	for (b = 0; b < 2; b++){
		/* dt chosen so the J steps are ~1e-4 J, well above the J2EQL tolerance */
		dt = 0.;
		for (k = 0; k < 3; k++){
			if (J_dot_body[b][k] != 0. && J_body[b][k] != 0.){
				double dt_k = 1e-4 * fabs(J_body[b][k] / J_dot_body[b][k]);
				if (dt == 0. || dt_k < dt) dt = dt_k;
			}
		}
		for (k = 0; k < 3; k++){
			J_plus[k] = J_body[b][k] + J_dot_body[b][k] * dt;
			J_minus[k] = J_body[b][k] - J_dot_body[b][k] * dt;
		}
		CKerr_Minverse(J_plus, Minv_plus, mass, spin);
		CKerr_Minverse(J_minus, Minv_minus, mass, spin);
		CKerr_Minv2Omega(Minv_plus, Omega_plus);
		CKerr_Minv2Omega(Minv_minus, Omega_minus);
		Gamma_fd[b] = (n_body[b] * (Omega_plus[0] - Omega_minus[0]) + k_body[b] * (Omega_plus[1] - Omega_minus[1]) + m_res * (Omega_plus[2] - Omega_minus[2])) / (2 * dt);
	}
	printf("Finite difference check (same J_dots): Gamma_inner = %.10e, Gamma_outer = %.10e, Gamma = %.10e \n", Gamma_fd[0], Gamma_fd[1], Gamma_fd[1] - Gamma_fd[0]);

	return(0);
}
#endif

#ifdef IS_RK4_J_PSI_STEP
/* One RK4 step of the actions and angles of both bodies (rk4_J_psi_step_openmp, J2J_dot.c): dJ/dt from the self-force, */
/* d(psi)/dt = Omega(J). Used by the resonance-aware evolution, src/python/J_evolve_resonant.py */
/* Usage (14 inputs): t  J_inner(3) psi_inner(3)  J_outer(3) psi_outer(3)  dt_max */
/*   t      = time at the start of the step (physical time, units of M) */
/*   psi    = (psi_r, psi_theta, psi_phi) in radians, measured from pericentre, the equatorial crossing with u_theta > 0, and phi = 0 */
/*   dt_max > 0: the step is not longer than dt_max (to end a step at a resonance crossing); dt_max <= 0: no limit */
/* The mass ratios, the spin, the self-force sum and its grid are those of pars.txt (compiled in), as for J_evolve_single_restart. */
/* Output: one row of 20 numbers on stdout, the state at the end of the step: */
/*   t  dt  J_inner(3) psi_inner(3) Omega_inner(3)  J_outer(3) psi_outer(3) Omega_outer(3) */
/* or the line "It plunged." if either body has no bound orbit. Nothing else goes to stdout: the driver reads this one line. */
int main(int argc, char **argv){
	int j;
	double t, y[12], y_new[12], dt_max, dt, Omega_new[6];

	if (argc != 15){
		fprintf(stderr, "Error: expected 14 inputs: t J_inner(3) psi_inner(3) J_outer(3) psi_outer(3) dt_max\n");
		return 1;
	}
	sscanf(argv[1], "%lg", &t);
	for (j = 0; j < 12; j++){sscanf(argv[2 + j], "%lg", &y[j]);}
	sscanf(argv[14], "%lg", &dt_max);

	if (rk4_J_psi_step_openmp(y, dt_max, GLOBALPAR_mu_inner, GLOBALPAR_mu_outer, GLOBALPAR_Nr_self, GLOBALPAR_Nt_self, GLOBALPAR_M, GLOBALPAR_astar, y_new, &dt, Omega_new) != 0){
		printf("It plunged.\n");
		return(0);
	}

	printf("%.17g %.17g", t + dt, dt);
	for (j = 0; j < 6; j++){printf(" %.17g", y_new[j]);}
	for (j = 0; j < 3; j++){printf(" %.17g", Omega_new[j]);}
	for (j = 6; j < 12; j++){printf(" %.17g", y_new[j]);}
	for (j = 3; j < 6; j++){printf(" %.17g", Omega_new[j]);}
	printf("\n");
	return(0);
}
#endif
