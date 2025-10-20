#ifndef IMFPS_H
#define IMFPS_H 1

#include "DifferentialIMFP.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

class IMFPs
{
public:
	IMFPs();
	~IMFPs();
	double IMFPsFunction(double T);
	double IMFPsEachShellFunction(double T, int shell);
protected:
private:
	//Integrand function for IMFP
	double IntegrandIMFPs(double E, double T, double b, double c,double d, double e, double f);

	//Integrand function for IMFP each shell
	double IntegrandIMFPsEachShell(double E, double T, double ashell, double c,double d, double e, double f);
	
	//parameter
	IntegralFunction *imfp_integralfunction;
	DifferentailIMFP *imfp_diffIMFP;

	double Precious;
	double EK[5];
	double EJ[5];
	bool   ExchangeFlag;

};
#endif