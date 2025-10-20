#ifndef EPSILON2OUTERSHELL_H
#define EPSILON2OUTERSHELL_H 1

#include "IntegralFunction.h"
#include "Epsilon2excitation.h"
#include <iostream>
#include <vector>
#include <cmath>

using namespace std;

class Epsilon2outershell
{
public:
	Epsilon2outershell();
	~Epsilon2outershell();
	double Epsilon2outershellFunction(double E, double K);

	void GetEcutj_Kandtj_K();

	double Gettj(double K, int shell);
	double GetEcutj(double K, int shell);
	double Getsj(int shell);
	std::vector<double> GetfjK(double K);
	//The contribution from each shell
	double EachShellEpsilon2outerFunction(double E, double K, int shell);
	//The momentum dependence of an outer ionization shell j consists of energy dispersion
	double EjDispersion(double K, double Ej);

	double GetEj(int i){return EJ[i];}

private:
	//The Drude function
	//double DrudeFunction(double E, double Ej, double fj, double rj);
	double DrudeFunction(double E, double Ej, double fj, double rj);

	//The Drude function depends on momentum transfer
	double MDrudeFunction(double E, double K, double Ej_k, double fj_k, double rj_k);

	//The ThetaFunction is the Heaviside Step function
	double ThetaFunction(double Omega, double E);

	//The Gaussian function
	double GaussianFunction(double E, double Ej, double Deltaj);

	//The derivative function refer to tJ
	double CalculatetJ(double omega, double Ecutj, double fj, double rj,double d,double e,double f);

	//The derivative function of the effective oscillator strength (EOS) function
	double DerivativeEOS(double E, double K, double Ej, double fj, double rj, double deltaj,double f = 0.0);

	//Calculate the effective oscillator strength fj_k
	double EffectiveOS(double E, double K, double Ej, double fj, double rj);

	//The relationship between fj


	double MDepfjdispersion(double K, double fj);

	//The function of fj(K,Ej)
	double FjKEjFunction(double K, double Ej, double fj, double rj);

	double IntegrandEachShell(double omega, double E, double K, double Ej, double fj_k, double rj_k,double deltaj);



	//The IntegralFunction
	IntegralFunction *Integralfunction;

	//Epsilon2excitation
	Epsilon2excitation *epsilon2excitation;

	//The parameters
	double PI;
	double Ep;
	double a0;
	double Ry;
	double Precision;
	double ElectronMass;
	double ProtonMass;

	double EJ[5];
	double DeltaJ[5];
	double rJ[5];
	double fJ[5];
	double sJ[5];
	double EcutJ[5];
	double tJ[5];

	std::vector<double> fjK;


	

};


#endif