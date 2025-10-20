#include "Epsilon2.h"
#include "Epsilon2excitation.h"
#include "Epsilon2kshell.h"
#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

Epsilon2::Epsilon2()
{
	eps2_epsilon2excitation = new Epsilon2excitation;
	eps2_epsilon2outershell = new Epsilon2outershell;
	eps2_epsilon2kshell     = new Epsilon2kshell;
}
Epsilon2::~Epsilon2()
{
}

double Epsilon2::Epsilon2EachShell(double E,double K,int a)
{
	double eachshell = 0.0;

	int shell = 0;
	shell = a;
	if (shell < 5)
	{
		eachshell = eps2_epsilon2excitation->EachShellEpsilon2excFunction(E, K, shell);
	}
	else if (shell == 9)
	{
		eachshell = eps2_epsilon2kshell->Epsilon2kshellFunction(E, K);
	} 
	else
	{
		eachshell = eps2_epsilon2outershell->EachShellEpsilon2outerFunction(E, K, shell-5);
	}
	return eachshell;
}
double Epsilon2::Epsilon2Function(double E,double K)
{
	double epsilon2 = 0.0;
	double epsilon2exc = eps2_epsilon2excitation->Epsilon2excFunction(E,K);
	double epsilon2outer = eps2_epsilon2outershell->Epsilon2outershellFunction(E,K);
	double epsilon2k  = eps2_epsilon2kshell->Epsilon2kshellFunction(E,K);
	epsilon2 = epsilon2exc + epsilon2outer + epsilon2k;
	/*
	double epsilon2test = 0.0;
		int k = 10;
		int shell = 0;
		for (shell = 0; shell < k; shell++)
		{
			epsilon2test += Epsilon2EachShell(E, K, shell);
		}*/
	
	return epsilon2;
}