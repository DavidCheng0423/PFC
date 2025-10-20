#ifndef EPSILON1_H
#define EPSILON1_H 1

#include "IntegralFunction.h"
#include "Epsilon2excitation.h"
#include "Epsilon2outershell.h"
#include <iostream>

using namespace std;
class Epsilon1
{
public:
	Epsilon1();
	~Epsilon1();
	double Epsilon1Function(double E,double K);

	double Epsilon1EachShell(double E,double K ,int shell);
private:
	
	Epsilon2excitation *eps1_epsilon2excitation;
	Epsilon2outershell *eps1_epsilon2outershell;
	// The Kramers-Kronig relations function
	double KramersKronigRelation(double E, double K, double Ej,double fj,double rj);

	// Kramers-Kronig of derivative Drude Function
	double KramersKronigDDrude(double E, double Ej, double fj, double rj);

	//The Gaussian function
	double GaussianFunction(double E, double Ej, double Deltaj);

	double IntegrandEpsilon1(double E, double K, double Ej, double fj, double rj, double deltaj,double f);



	//The IntegralFunction
	IntegralFunction *eps1_integralfunction;

	//The parameters
	double PI;
	double Ep;
	double a0;
	double Ry;
	double Precision;


	double EK[5];

	double rK[5];
	double fK[5];
	double aK[5];
	double bK[5];
	double cK[5];

	double EJ[5];
	double DeltaJ[5];
	double rJ[5];
	double fJ[5];
	double sJ[5];
	double EcutJ[5];
	double tJ[5];
};
#endif