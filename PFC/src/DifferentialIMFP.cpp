#include "DifferentialIMFP.h"
#include "Eta2.h"
#include "Epsilon2outershell.h"
#include "Epsilon2excitation.h"
#include <iostream>

using namespace std;

DifferentailIMFP::DifferentailIMFP():PI(3.1415926535897932),Ep(21.46),a0(5.291772192e-11),Ry(13.606),
	Precision(1e-5),ElectronMass(5.11e5),ProtonMass(9.38e8),ReducedPlanckConstant(6.58211928e-16)
{
	dimfp_integralfunction = new IntegralFunction;
	dimfp_eta2             = new Eta2;
	dimfp_epsilonouter     = new Epsilon2outershell;
	dimfp_epsilonexcitation= new Epsilon2excitation;
	double Tdj[5] = {-0.14, -0.18, -0.21, -0.40, -0.0};
	double Tdk[5] = {-0.25, -0.25, -0.25, -0.25, -0.25};
	for (int i = 0; i< 5; i++)
	{
		DEj[i] = dimfp_epsilonouter->GetEj(i);
		DEk[i] = dimfp_epsilonexcitation->GetEk(i);
		Ddj[i] = Tdj[i];
		Ddk[i] = Tdk[i];
	}
}

DifferentailIMFP::~DifferentailIMFP()
{
	delete dimfp_integralfunction;
	delete dimfp_eta2;
}

// integral K momentum transfer
double DifferentailIMFP::IntegrandDIMFP(double K, double E, double b, double c,double d, double e, double f)
{
	double inte_dimfp = 0.0;

	inte_dimfp = 1.0/K * (dimfp_eta2->Eta2Function(E, K));

	return inte_dimfp;
}

double DifferentailIMFP::DiffIMFPFunction(double T, double E)
{
	double diffIMFP = 0.0;
	double lowerbound = 0.0;
	double upperbound = 0.0;

	// 	lowerbound = 1.0/(a0 * ReducedPlanckConstant) * sqrt(2.0 * ElectronMass) * (sqrt(T) - sqrt(T - E));
	// 	upperbound = 1.0/(a0 * ReducedPlanckConstant) * sqrt(2.0 * ElectronMass) * (sqrt(T) + sqrt(T - E));

	lowerbound = 1.0/a0 * (sqrt(T/Ry) - sqrt((T - E)/Ry));
	upperbound = 1.0/a0 * (sqrt(T/Ry) + sqrt((T - E)/Ry));

	diffIMFP = dimfp_integralfunction->GaussAdaptiveBipartition(this, 
		&DifferentailIMFP::IntegrandDIMFP, lowerbound ,upperbound, 
		Precision, E, 0.0, 0.0, 0.0, 0.0, 0.0);

	diffIMFP = 1/(PI*a0*T) * diffIMFP;

	return diffIMFP;
}

double DifferentailIMFP::IntegrandDIMFPEachShell(double K,double E, double ashell, double c,double d, double e, double f)
{
	double inte_diffIMFP_each = 0.0;
	int shell = 0;
	shell = (int)ashell;

	inte_diffIMFP_each = dimfp_eta2->Eta2EachShellFunction(E, K, shell);

	inte_diffIMFP_each = 1.0/K * inte_diffIMFP_each;

	return inte_diffIMFP_each;
}

// Differential IMFP function for shells
double DifferentailIMFP::DiffIMFPFEachShellFunction(double T, double E, int ashell)
{
	double diffIMFP_each = 0.0;
	double lowerbound = 0.0;
	double upperbound = 0.0;

	double shell = (double)ashell;

	// 	lowerbound = 1.0/(a0 * ReducedPlanckConstant) * sqrt(2.0 * ElectronMass) * (sqrt(T) - sqrt(T - E));
	// 	upperbound = 1.0/(a0 * ReducedPlanckConstant) * sqrt(2.0 * ElectronMass) * (sqrt(T) + sqrt(T - E));

	lowerbound = 1.0/a0 * (sqrt(T/Ry) - sqrt((T - E)/Ry));
	upperbound = 1.0/a0 * (sqrt(T/Ry) + sqrt((T - E)/Ry));

	diffIMFP_each = dimfp_integralfunction->GaussAdaptiveBipartition(this,
		&DifferentailIMFP::IntegrandDIMFPEachShell, lowerbound, upperbound,
		Precision, E, shell, 0.0, 0.0, 0.0, 0.0);

	diffIMFP_each = 1/(PI*a0*T) * diffIMFP_each;

	bool LowECFlag = false;//控制低能校正//2015/03/13低能校正在电子交换效应中已经启用,导致重复校正.
	if (LowECFlag)
	{
		double Phi = 0.0;
		Phi = LowEnergyCorrection(T, ashell);
		diffIMFP_each *= Phi;
	}
	
	return diffIMFP_each;
}

//Exchange Effect Correction
double DifferentailIMFP::DiffIMFPFEachShellWithEXC(double T, double E, int ashell)
{
	double ExcdiffIMFP_each = 0.0;
	double ExcdiffIMFP_each1= 0.0;
	double ExcdiffIMFP_each2= 0.0;

	double Emax = 0.0;
	double Ej = 0.0;
	if (ashell < 5)
	{
		Ej = DEk[ashell];
		Emax = T;//2015/3/10激发不涉及电子交换效应修正
	} 
	else
	{
		Ej = DEj[ashell-5];
		Emax = (T + Ej)/2.0;//2015/3/10只有电离涉及电子交换效应修正
	}
	
	if (ashell >= 5)
	{
		if ((E < Ej) ||(E > Emax))
		{
			ExcdiffIMFP_each = 0.0;
			return ExcdiffIMFP_each;//电离E的取值范围为Emin=Ej,Emax=(T+Ej)/2
		}
	}

	//Exchange Effects 只针对电离部分
	if (ashell < 5)
	{
		ExcdiffIMFP_each = DiffIMFPFEachShellFunction(T, E, ashell);
	} 
	else
	{
		ExcdiffIMFP_each1 = DiffIMFPFEachShellFunction(T, E, ashell);
		ExcdiffIMFP_each2 = DiffIMFPFEachShellFunction(T, T+Ej-E, ashell);

		ExcdiffIMFP_each = ExcdiffIMFP_each1 + ExcdiffIMFP_each2
			- (1-sqrt(Ej/T))*sqrt(ExcdiffIMFP_each1*ExcdiffIMFP_each2);
	}
	bool LowECFlag = true;//控制低能校正
	if (LowECFlag)
	{
		double Phi = 0.0;
		Phi = LowEnergyCorrection(T, ashell);
		ExcdiffIMFP_each *= Phi;
	}

	return ExcdiffIMFP_each; 
}

double DifferentailIMFP::LowEnergyCorrection(double T, int ashell)
{
	double Phi = 0.0;
	double Ej = 0.0;
	double dj = 0.0;

	if (ashell < 5)
	{
		Ej = DEk[ashell];
		dj = Ddk[ashell];
	}
	else
	{
		Ej = DEj[ashell-5];
		dj = Ddj[ashell-5];
	}

	if (T < Ej)
	{
		Phi = 0.0;
	} 
	else
	{
		Phi = 1-exp(dj*(T/Ej - 1));
	}
	//如果是k层，则不进行校正
	if (ashell == 9)
	{
		Phi = 1.0;
	}
	return Phi;
}