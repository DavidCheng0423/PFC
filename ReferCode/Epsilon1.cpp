#include "Epsilon1.h"
#include <iostream>
#include <cmath>

using namespace std;

Epsilon1::Epsilon1():PI(3.1415926535897932),Ep(21.46),a0(5.291772192e-11),Ry(13.606),
Precision(1e-8)
{
	eps1_integralfunction   = new IntegralFunction;
	eps1_epsilon2excitation = new Epsilon2excitation;
	eps1_epsilon2outershell = new Epsilon2outershell;
	double TEk[5] = {8.27,  10.55,  12.65,  14.40,  16.70};
	double Trk[5] = {2.00,   2.70,   3.35,   3.40,   3.60};
	double Tfk[5] = {0.01200,0.02430, 0.0255, 0.0240,0.02350};


	double Tak[5]    = {3.82,   2.47,   2.47,   3.01,   2.44};
	double Tbk[5]    = {0.0272, 0.0295, 0.0311, 0.0111, 0.0633};
	double Tck[5]    = {0.0980, 0.0750, 0.0740, 0.7650, 0.4250};

	double TEj[5]    = {11.89,  14.00,  17.65,  31.80, 540.00};
	double Trj[5]    = {27.50,  29.00,  15.00, 120.00, 220.00};
	double Tfj[5]    = {0.1760, 0.3150, 0.1500, 0.0780, 0.1608};
	double TDeltaj[5]= {1.10,   0.60,   0.80,   1.00,   1.00};
	double Tsj[5]    = {4.48,   4.48,   4.48,   3.80,   4.48};
	double TEcutj[5] = {1.00e02,1.00e02,1.00e02,5.00e02,1.00e06};

	int i=0;
	for (i=0; i<5; i++)
	{
		EK[i] = TEk[i];
		rK[i] = Trk[i];
		fK[i] = Tfk[i];
		aK[i] = Tak[i];
		bK[i] = Tbk[i];
		cK[i] = Tck[i];
		
		EJ[i] = TEj[i];
		DeltaJ[i]=TDeltaj[i];
		rJ[i] = Trj[i];
		fJ[i] = Tfj[i];
		sJ[i] = Tsj[i];
		EcutJ[i] = TEcutj[i];

	}
	
}
Epsilon1::~Epsilon1()
{}


double Epsilon1::KramersKronigRelation(double E, double K, double Ej,double fn, double rn)
{
	double kkrelation = 0.0;

	double E0 = Ej;
	double En = eps1_epsilon2outershell->EjDispersion(K, E0);
	double E02 = E0*E0;
	double Tol = 1.0e-8;
	double E2 = E*E;
	double En2 = En * En;
	double QE = pow(( En2 - E2),2) + pow(rn,2)*E2;
	double Part1 = 1/(2.0* rn)*PI*(En2 - E2);
	double Part2 = E/2.0 * log(abs((En - E + Tol)/(En + E)));
	double Part3 = 0.0;
	double Part4 = 0.0;
	double Part5 = 2.0/PI;
	double Lamda = 0.0;

	if (rn > (2.0*En))
	{
		Lamda = sqrt(rn*rn/4.0 - En2);
		
		Part3 = 1/(2.0*rn)*(En2 - E2)* atan(rn * E0/(En2 - E02));
		Part4 = 1/(4.0*Lamda)*(En2 + E2) * atan(2.0*Lamda * E0/(En2 + E02));
		kkrelation = Part5 * fn *rn/QE * (Part1 - Part2 - Part3 - Part4);
	} 
	else
	{
		Lamda = sqrt(En2 - rn*rn/4.0);
		
		Part3 = 1/(2.0*rn)*(En2 - E2)* atan(rn * E0/(2.0*(En2 - E02))); 
		Part4 = 1/(8.0*Lamda)*(En2 + E2) * log((En2 + E02 + 2.0*E0*Lamda)/(En2 + E02 - 2.0*E0*Lamda));
		kkrelation = Part5 * fn * rn/QE * (Part1 - Part2 - Part3 -Part4);
	}
	
	return kkrelation;
}

// Kramers-Kronig of derivative Drude Function
double Epsilon1::KramersKronigDDrude(double E, double Ek, double fk, double rk)
{
	double kkddrude = 0.0;
	double Ej2 = Ek * Ek;
	double E2 =E * E;
	double rj2 = rk * rk;
	double QE = pow((Ej2 -E2),2) + rj2*E2;
	
	kkddrude = fk*(Ej2 - E2)*(pow((Ej2 - E2),2)+3.0*rj2*E2)/pow(QE,2);

	return kkddrude;
}

double Epsilon1::GaussianFunction(double E, double Ej, double deltaj)
{
	double gaussianFunction = exp(-((E-Ej)*(E-Ej))/(2*deltaj*deltaj));
	return gaussianFunction;
}

double Epsilon1::IntegrandEpsilon1(double omega, double E, double K, double Ej, double fj, double rj, double deltaj)
{
	double integrandepsilon1 = 0.0;
	integrandepsilon1 = KramersKronigRelation(E, K, omega, fj, rj)*GaussianFunction(omega, Ej, deltaj);
	return integrandepsilon1;
}

double Epsilon1::Epsilon1EachShell(double E,double K, int shell)
{
	if (shell > 9)
	{
		throw "out of range";
	}
	double eachshell = 0.0;

	double lowboundary = 0.0;
	double upboundary = 0.0;

	double fj = 0.0;
	double rj = 0.0;
	double Ej = 0.0;
	double Deltaj = 0.0;

	double ak = 0.0;
	double bk = 0.0;
	double ck = 0.0;

	if (shell < 5 )
	{
		fj = fK[shell];
		rj = rK[shell];
		Ej = EK[shell];
		ak = aK[shell];
		bk = bK[shell];
		ck = cK[shell];

		fj = eps1_epsilon2excitation->FkDispersion(K, fj, ak, bk, ck);
		eachshell = Ep *Ep *KramersKronigDDrude(E, Ej, fj, rj);
	}
	else if (shell == 9)
	{
		eachshell = 0.0;	//2015/3/10根据Michael Dingfelder 2014年的文章;
	}
	else
	{
		shell -= 5; 
		fj = fJ[shell];
		rj = rJ[shell];
		Ej = EJ[shell];
		Deltaj = DeltaJ[shell];
		lowboundary = EJ[shell] - DeltaJ[shell];
		upboundary = EJ[shell] + DeltaJ[shell];
		eachshell = eps1_integralfunction->GaussAdaptiveBipartition(this, &Epsilon1::IntegrandEpsilon1,lowboundary,upboundary,Precision,E,K,Ej,fj,rj,Deltaj);
		eachshell = Ep * Ep * eachshell;
	}

	return eachshell;
}
double Epsilon1::Epsilon1Function(double E, double K)
{
	double epsilon1 = 0.0;

	int TotalshellN = 10;
	int shell = 0;

	for (shell = 0; shell < TotalshellN; shell++)
	{
		epsilon1 += Epsilon1EachShell(E, K,shell);
	}

	epsilon1 += 1.0;

	return epsilon1;
}