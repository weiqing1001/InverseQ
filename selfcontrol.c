#include "su.h"
#include "segy.h"
#include "header.h"

/*********************** self documentation **********************************/
char *sdoc[] = {
"									     ",
" The subroutine program is to do the inverseQ filter,the input data is *.su   ",
" and the output data  type is *.su                                            ",
"                                      ",
"                ",
"             ",
"          ",
"         ",
NULL};
#define LOOKFAC 2 /* Look ahead factor for npfao */
#define PFA_MAX 720720 /* Largest allowed nfft */

static void calc_A(double dt, int ns, int nfreq, double d_omega, double omega_h, \
                   double sigma2, double *Q, complex **A, double **B);

float cal_f(complex *U, double d_omega, int nfreq);

static void calc_window(float d_omega, int nfreq, float omegap, float c, float Glim,  float *ratio);

/* global SEGY declaration */
segy trace;
segy q_tr;

int main(int argc,char **argv)
{
 /*	Define some varibles  */
	int i, j, k, npad, nfreq, nfft, nspadding, verbose, ns, ntr;
	double dt, f0, sigma, df, d_omega, omega_h, Glim;
	float *data; 
	float *s, *s1, c, *ratio, *ratio1, *ratio2;
	double *Q, **B;
	complex **A;
	complex *U, *U1, *U2;
	int mode; /*mode=0 Q is given here; mode=1 Q is given from file*/
        FILE *q_file;
	
	initargs (argc, argv) ;
//	requestdoc (1) ;

	/* read the first trace from a SU file */
	if(!gettr(&trace))
	{
		 err("can't get the first tarce");
	}

	/*let user can set some varibles */
	if(!getpardouble("dt", &dt))
	{
		if(trace.dt){
			dt = ((float) trace.dt) / 1000000.0f;
		}else{
			dt = 0.001f;
			warn("trace.dt not set, assuming dt=0.001");
		}
	}
	if(!getpardouble("f0", &f0)) f0 = 50.0f;
	if(!getparint("ntr", &ntr)) ntr = 1;
	if(!getparint("mode", &mode)) mode = 0;
        if(!getparfloat("c", &c)) c = 0.5;
	if(!getparint("npad", &npad)) npad = 1;
	if(!getpardouble("glim", &Glim)) Glim = 20.0;
	if(!getparint("verbose", &verbose)) verbose = 0;
	sigma = exp(-0.1151 * Glim );
	warn("sigma=%f, Glim=%f", sigma, Glim);

	if(mode == 1)   q_file = efopen("q_file.su", "r");
	/* get info from the first trace */
	ns = trace.ns;
	if(verbose) warn("ns = %d", ns);
	/* compute some basic parameters */
	nspadding = npad * ns;
	nfft = npfaro(nspadding, LOOKFAC * nspadding);
	if(nfft >= SU_NFLTS || nfft >= PFA_MAX)
	{
		err("Padded nt=%d --- too big", nfft);
	}
	nfreq = nfft / 2 + 1;
	df = 1.0 / (dt * nfft);
	d_omega = 2.0 * PI * df;
	omega_h = 2.0 * PI * f0;
	if(verbose)
	{
		warn("nfft = %d, nfreq = %d, df = %f, d_omega = %f",  \
		      nfft, nfreq, df, d_omega);	
	}
	/* alloc some varibles space */	
	data = ealloc1float(ns);
	Q = ealloc1double(ns);
	A = ealloc2complex(nfreq, ns);
	B = ealloc2double(nfreq, ns);
	U = ealloc1complex(nfreq);
	U1 = ealloc1complex(nfreq);
	U2 = ealloc1complex(nfreq);
        ratio = ealloc1float(nfreq);
        ratio1 = ealloc1float(nfreq);
        ratio2 = ealloc1float(nfreq);
	s = ealloc1float(nfft);
	s1 = ealloc1float(nfft);
	
	j = 0;
	
	double *max;
	max = ealloc1double(ns);

	i = 0;	

	do /*for(i = 0; i < ntr; i ++)*/
	{
		memset((void *)s, (int)'\0', nfft*FSIZE);
		memcpy((void *)s, (const void *) trace.data, ns * FSIZE);


                if(mode == 1)
                {
                        fgettr(q_file, &q_tr);
                        memcpy((void *)Q, (const void *) q_tr.data, ns * FSIZE);
                        calc_A(dt, ns, nfreq, d_omega, omega_h, sigma, Q, A, B);

	                calc_window(d_omega, nfreq, omega_h,  c, Glim, ratio);


                	for(j = 0; j < ns; j ++){
                        	for(k = 0; k < nfreq; k ++)
                                	B[j][k] = B[j][k] * ratio[k];
                	}
                }
		if(mode == 0)
		{
        		for(j = 0; j < ns; j ++)
       			{
				Q[j] = 400 / pow(2.0,i);
			}
			calc_A(dt, ns, nfreq, d_omega, omega_h, sigma, Q, A, B);
        

			calc_window(d_omega, nfreq, omega_h,  c, Glim, ratio);
		
			for(j = 0; j < ns; j ++){
				for(k = 0; k < nfreq; k ++)
					B[j][k] = B[j][k] * ratio[k];
			}
		}
		/* init farray varible */
		i ++;
		/* forward FFT transform */
		pfarc(-1, nfft, s, U); 
		/* loop every sampling point to do inverse Q */
		for(j = 0; j < ns; j ++)
		{
			for(k = 0; k < nfreq; k ++)  /* Inverse Q computation */
			{
				U1[k] = cmul(U[k], A[j][k]);
				U1[k] = crmul(U1[k], B[j][k]);
		//		U1[k] = cadd(crmul(U[k], ratio1[k]), crmul(U1[k], ratio2[k]));
			}
			pfacr(1, nfft, U1, s);  /* inverse FFT transform */
			data[j] = s[j];
		}
/*                memset((void *)s, (int)'\0', nfft*FSIZE);
                memcpy((void *)s, (const void *)data, ns * FSIZE);
		pfarc(-1, nfft, s, U1);
		for(j = 0; j < nfreq; j ++)
		{
			U2[j] = cadd(crmul(U[j], ratio1[j]) , crmul(U1[j], ratio2[j]));
		}
		pfacr(1, nfft, U2, s1);
		for(j = 0; j < ns; j ++)
			data[j] = s1[j];*/
		memcpy((void *) trace.data, (const void *)data, ns * FSIZE);
		puttr(&trace);	 // output a trace data to the file 
		if(i % 100 == 0)
			warn("The %d is done!", i);
	}while(gettr(&trace));
	/* free the farray pointer */
	free1float(data);
	free1double(Q);
	free1complex(U);
	free1complex(U1);
	free1complex(U2);
	free1float(ratio);
	free1float(ratio1);
	free1float(ratio2);
	free1double(max);
	free2complex(A);
	free2double(B);
	free1float(s);
	free1float(s1);
	/* output some informations and exit */
	warn ("Inversion Q computation is over!");
	return EXIT_SUCCESS ;
}

static void calc_A(double dt, int ns, int nfreq, double d_omega, double omega_h, \
                   double sigma2, double *Q, complex **A, double **B)
/*****************************************************************************
 Make the inverse Q filter matrix A[i][j]
******************************************************************************
Input:
  dt 		    sampling interval
  ns		    the samples in the seismic trace
  nfreq         FFT transform complex numbers
  d_omega       frequency interval
  omega_h       tuning parameter related to the highest possible freqency
  sigma2        the stabilization factor
  Q[ns]         seicmic trace Q-value

Output:
  A[ns][nfreq]  inverse Q-filter*/
{
	int i, j;
	double delta, gama, fvalue1, fvalue2;
	complex phase;
	double  		*omega;
	double  		*BetaSum, *PhaseSum;
	
	omega = ealloc1double(nfreq);
	BetaSum = ealloc1double(nfreq);
	PhaseSum = ealloc1double(nfreq);
	
	for(j = 0; j < nfreq ; j ++)
	{
		omega[j] = (float)j * d_omega;
		A[0][j] = cmplx(1.0, 0.0);
		B[0][j] = 1.0 ;
		BetaSum[j] = 0.0;
		PhaseSum[j] = 0.0;
	}
	/* - i * dt * omega[j] */ 
	for(i = 1; i< ns; i ++)
	{
		A[i][0] = cmplx(1.0, 0.0);
		B[i][0] = 1.0;
		for(j = 1; j < nfreq; j ++)
		{
			gama = 1.0 / (PI * Q[i]);
			fvalue1 = (pow((omega[j] / omega_h), -gama) - 1.0 ) * omega[j] * dt;
			fvalue2 = pow((omega[j] / omega_h), -gama) * omega[j] * dt / (2.0 * Q[i]);
			PhaseSum[j] = PhaseSum[j] + fvalue1;
			BetaSum[j]  = BetaSum[j] + fvalue2;
		
			phase = cmplx(0.0, PhaseSum[j]);
			A[i][j] = cwp_cexp(phase);
			delta = exp(-BetaSum[j]);
			B[i][j] = 1.0 /  (delta + sigma2);
		}
	}
	free1double(omega);
	free1double(BetaSum);
	free1double(PhaseSum);
}
static void calc_window(float d_omega, int nfreq, float omegap, float c, float Glim,  float *ratio)
{
        int i;
        float *omega;
        omega = ealloc1float(nfreq);
        for(i = 0; i < nfreq; i ++)
                omega[i] = i * d_omega;
        for(i = 0; i < nfreq; i ++)
        {
              if(omega[i] < omegap)
 	             	ratio[i] = 1.0;
              else
 			ratio[i] = (1.0 - 1.0 / (pow(10.0, Glim / 20.0))) * exp(-(omega[i] - omegap) * (omega[i] - omegap) / (2.0 * c * omegap * c * omegap)) + 1.0 / (pow(10.0, Glim / 20.0));
         }
         free1float(omega);
}

