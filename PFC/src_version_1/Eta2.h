#ifndef ETA2_H
#define ETA2_H

#include "Epsilon1.h"
#include "Epsilon2.h"
#include "Epsilon2excitation.h"
#include "Epsilon2kshell.h"
#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

class Eta2
{
public:
	Eta2();
	~Eta2();
	double Eta2Function(double E,double K);
	double Eta2EachShellFunction(double E,double K,int shell);

private:
	Epsilon1 *eta2_epsilon1;
	Epsilon2 *eta2_epsilon2;
};

#endif