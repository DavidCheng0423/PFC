#ifndef EPSILON2KSHELL_H
#define EPSILON2KSHELL_H

#include <iostream>
#include <cmath>

using namespace std;

class Epsilon2kshell
{
public:
	Epsilon2kshell();
	~Epsilon2kshell();
	// The contribution from the oxygen K shell
	double Epsilon2kshellFunction(double E, double K);

private:
	
	//
	double GOSFunction(double E, double K);

	//The parameters
	double epsilon2kshell;
	
	double PI;
	double Ep;
	double a0;
	double Ry;

	double Zeff;
	double FactorX;
	double EK;


	double Z;
	double ElectronMass;
	double ProtonMass; 
};

#endif