#ifndef EPSILON2_H
#define EPSILON2_H 1

#include "Epsilon2.h"
#include "Epsilon2excitation.h"
#include "Epsilon2kshell.h"
#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;
class Epsilon2
{
public:
	Epsilon2();
	~Epsilon2();
	double Epsilon2Function(double E,double K);
	double Epsilon2EachShell(double E, double K,int shell);

private:
	Epsilon2excitation *eps2_epsilon2excitation;
	Epsilon2outershell *eps2_epsilon2outershell;
	Epsilon2kshell     *eps2_epsilon2kshell;

};
#endif