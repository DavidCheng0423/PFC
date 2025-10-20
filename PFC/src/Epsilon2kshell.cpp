#include "Epsilon2kshell.h"
#include <iostream>
#include <cmath>

using namespace std;

Epsilon2kshell::Epsilon2kshell():epsilon2kshell(0.0),PI(3.1415926535897932),Ep(21.46),a0(5.291772192e-11),Ry(13.606),
Zeff(7.700),FactorX(2.033),Z(10.0),ElectronMass(5.11e5),ProtonMass(9.38e8)
{
	EK = 539.0; 
}
Epsilon2kshell::~Epsilon2kshell()
{

}

//
double Epsilon2kshell::GOSFunction(double E, double K)
{
	double gos = 0.0;
	double Zeff2 = Zeff *Zeff;
	double Ka0 = K*a0;
	double Ka02 = Ka0 * Ka0;
	double kappa0 = 0.0;
	double kappa02 = 0.0;
	double Part1 = 0.0;
	double Part2 = 0.0;
	double Part3 = 0.0;
	double Part4 = 0.0;
	
	
	if (E > (Ry * Zeff2))
	{
		kappa0 = sqrt(E/Ry- Zeff2);
		kappa02 = kappa0 * kappa0;
		Part1 = (Ka0 + kappa0)*(Ka0 + kappa0) + Zeff2;
		Part2 = (Ka0 - kappa0)*(Ka0 - kappa0) + Zeff2;
		Part3 = atan(2.0*kappa0*Zeff/(Ka02 - kappa02 + Zeff2));
		
		if (Part3 < 0.0)
		{
			Part3 += PI;
		}

		double Phi1 = pow(Zeff,12)/(pow(Part1,3)*pow(Part2,3));
		double Phi2 = exp(-2.0*(Zeff/kappa0) * Part3);
		double Phi3 = 1/(1 - exp(-2.0 * PI *Zeff/kappa0));
		gos = 128.0 * E/(Ry*Ry)*(Ka02 + E/(3.0*Ry))
			*pow(Zeff,6)/(pow(Part1,3)*pow(Part2,3))
			*exp(-2.0*(Zeff/kappa0) * Part3)      
			//*exp(-2.0*(Zeff2/kappa0) * Part3) change the Zeff2 to Zeff, but in the paper it is Zeff2
			*1/(1 - exp(-2.0 * PI *Zeff/kappa0));
	} 
	else
	{
		kappa0 = sqrt(Zeff2 - E/Ry);
		Part1 = pow((Ka02 - E/Ry),2)+4.0*Ka02*Zeff2;
		Part2 = 2.0*Zeff*kappa0/(Ka02-E/Ry+2.0*Zeff2);
		Part3 = (1-Part2)/(1+Part2);
		Part4 = Zeff/kappa0;
		gos = 128.0*E/(Ry*Ry)*(Ka02 + E/(3.0*Ry))
			*pow(Zeff,6)/pow(Part1,3)
			*pow(Part3,Part4);
	}
	return gos;
}

// The contribution from the oxygen K shell
double Epsilon2kshell::Epsilon2kshellFunction(double E, double K)
{
	double F_EK = 0.0;
	if (E < EK)
	{
		epsilon2kshell = 0.0;
	} 
	else
	{
		epsilon2kshell = PI/2 * Ep * Ep * FactorX /(Z*E) * GOSFunction(E,K);
	}
	return epsilon2kshell;
}