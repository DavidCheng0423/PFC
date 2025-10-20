#include "Eta2.h"
#include "Epsilon1.h"
#include "Epsilon2.h"
#include "Epsilon2excitation.h"
#include "Epsilon2kshell.h"
#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

Eta2::Eta2()
{
	eta2_epsilon1 = new Epsilon1;
	eta2_epsilon2 = new Epsilon2;
}

Eta2::~Eta2()
{
	delete eta2_epsilon1;
	delete eta2_epsilon2;
}

double Eta2::Eta2Function(double E,double K)
{
	double eta2 = 0.0;
	double epsilon1sum = eta2_epsilon1->Epsilon1Function(E, K);
	double epsilon2sum = eta2_epsilon2->Epsilon2Function(E, K);
	
	eta2 = epsilon2sum/(pow(epsilon1sum, 2) + pow(epsilon2sum, 2));

	return eta2;
}

double Eta2::Eta2EachShellFunction(double E,double K,int shell)
{
	double eta2eachshell = 0.0;
	eta2eachshell = eta2_epsilon2->Epsilon2EachShell(E, K, shell);
	double epsilon1sum = eta2_epsilon1->Epsilon1Function(E, K);
	double epsilon2sum = eta2_epsilon2->Epsilon2Function(E, K);
	double epsilonsum = pow(epsilon1sum, 2) + pow(epsilon2sum, 2);
	
	eta2eachshell = eta2eachshell/epsilonsum;
	
	return eta2eachshell;
}