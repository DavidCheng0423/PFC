#pragma 
#ifndef STOPPINGPOWER_H
#define STOPPINGPOWER_H 1

#include "DifferentialIMFP.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

class StoppingPower
{
public:
	StoppingPower();
	~StoppingPower();
	double SPFunction(double T);
	double SPEachShellFunction(double T, int shell);
private:
	//Integrand function for SP
	double IntegrandSP(double E, double T, double b, double c,double d, double e, double f);

	//Integrand function for SP each shell
	double IntegrandSPEachShell(double E, double T, double ashell, double c,double d, double e, double f);

	//parameter
	IntegralFunction *SP_integralfunction;
	DifferentailIMFP *SP_diffSP;

	double Precious;
	double EK[5];
	double EJ[5];
	bool   ExchangeFlag;
};
#endif