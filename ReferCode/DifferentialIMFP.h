#ifndef DIFFERENTIALIMFP_H
#define DIFFERENTIALIMFP_H

#include "Eta2.h"
#include "IntegralFunction.h"
#include <iostream>

class Epsilon2outershell;
class Epsilon2excitation;

using namespace std;

class DifferentailIMFP
{
public:
	DifferentailIMFP();
	~DifferentailIMFP();
	double DiffIMFPFunction(double T, double E);

	double DiffIMFPFEachShellFunction(double T, double E, int shell);

	double DiffIMFPWithEXC(double T, double E);

	double DiffIMFPFEachShellWithEXC(double T, double E, int shell);

private:
	
	// Integrand function of DIMFP
	double IntegrandDIMFP(double K, double E, double b, double c,double d, double e, double f);

	// Integrand function of DIMFP each shell
	double IntegrandDIMFPEachShell(double K, double E, double ashell, double c,double d, double e, double f);
	
	IntegralFunction   *dimfp_integralfunction;
	Eta2               *dimfp_eta2;
	Epsilon2outershell *dimfp_epsilonouter;
	Epsilon2excitation *dimfp_epsilonexcitation;

	double LowEnergyCorrection(double T, int ashell);

	//The parameters
	double PI;
	double Ep;
	double a0;
	double Ry;
	double Precision;
	double ElectronMass;
	double ProtonMass;
	double ReducedPlanckConstant;//6.582 119 28E-16 eV*s  1.054571726E-34 J*s
	double DEj[5];
	double DEk[5];
	double Ddk[5];
	double Ddj[5];
};


#endif