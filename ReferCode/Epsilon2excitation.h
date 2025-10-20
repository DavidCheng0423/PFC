#ifndef EPSILON2EXCITATION_H
#define EPSILON2EXCITATION_H 1

#include <iostream>
#include <cmath>

class Epsilon2excitation
{
public:
	Epsilon2excitation();
	~Epsilon2excitation();
	double Epsilon2excFunction(double E, double K);
	//The contribution from each shell
	double EachShellEpsilon2excFunction(double E, double K,int shell);

	// Sum of the momentum dependence fk(K)
	double SumMDfk(double K);

	double Sumfk(void);

	// The momentum dependence fk dispersion fk(K)
	double FkDispersion(double K, double fk, double ak, double bk, double ck);

	double GetEk(int i){return EK[i];}

private:
	//The derivative Drude function
	double DerivativeDrudeFunction(double E, double Ek, double fk, double rk);



	//The derivative Drude function depends on momentum transfer
	double  MDerivativeDrudeFunction(double E, double Ek, double fk_0, double fk_k,double rk_k);

	//The parameters
	double epsilon2exc;
	double PI;
	double Ep;
	double a0;
	double Ry;

	double EK[5];

	double rK[5];
	double fK[5];
	double aK[5];
	double bK[5];
	double cK[5];


	double ElectronMass;
	double ProtonMass;
};



#endif