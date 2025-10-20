#include "StoppingPower.h"
#include "DifferentialIMFP.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

StoppingPower::StoppingPower():Precious(1.0e-5)
{
	SP_diffSP = new DifferentailIMFP;
	SP_integralfunction = new IntegralFunction;
	double TEk[5] = {8.27,  10.55,  12.65,  14.40,  16.70};
	double TEj[5] = {11.89,  14.00,  17.65,  31.80, 540.00};

	int i = 0;
	for (i = 0; i < 5; i++)
	{
		EK[i] = TEk[i];
		EJ[i] = TEj[i];
	}
	ExchangeFlag = true;
}
StoppingPower::~StoppingPower()
{
	delete SP_diffSP;
	delete SP_integralfunction;
}

/*
double StoppingPower::IntegrandSPs(double E, double T, double b, double c,double d, double e, double f)
{
	double inte_SPs = 0.0;

	inte_SP = imfp_diffIMFP->DiffIMFPFunction(E, T);

	return inte_SP;
}*/




double StoppingPower::IntegrandSPEachShell(double E, double T, double ashell, double c,double d, double e, double f)
{
	double inte_SP_each = 0.0;
	int shell = 0;
	shell = (int)ashell;

	if (ExchangeFlag)
	{
		inte_SP_each = SP_diffSP->DiffIMFPFEachShellWithEXC(T, E, shell);
	} 
	else
	{
		inte_SP_each = SP_diffSP->DiffIMFPFEachShellFunction(T, E, shell);
	}

	inte_SP_each *= E;

	return inte_SP_each;
}

double StoppingPower::SPEachShellFunction(double T, int shell)
{
	double SP_each = 0.0;
	double ashell  = 0.0;
	double lowerbound = 0.0;
	double upperbound = 0.0;

	ashell = (double)shell;
	//使用全局ExchangeFlag控制替换局部交换效应激活控制

	if (ExchangeFlag)
	{
		if (shell < 5)
		{
			lowerbound = 7.5;
			upperbound = T;	//2015/3/7电子交换效应不涉及激发,删除upperbound = (T + EK[shell])/2.0;
		} 
		else
		{
			lowerbound = EJ[shell-5];	//2014/7/6修改,数组指针错误EJ[shell]改为EJ[shell-5]
			upperbound = (T + EJ[shell-5])/2.0;
			if (upperbound < lowerbound)
			{
				upperbound = lowerbound;
			}
		}
	} 
	else
	{
		if (shell < 5)
		{
			lowerbound = 7.5;
			upperbound = T;
		} 
		else
		{
			//shell -= 5;
			lowerbound = EJ[shell-5];
			upperbound = T;
			if (upperbound < lowerbound)
			{
				lowerbound = upperbound;
			}
		}
	}

	if ((upperbound-lowerbound) < 0.1 )
	{
		SP_each = 0.0;
	} 
	else
	{
		SP_each = SP_integralfunction->GaussAdaptiveBipartition(this,
			&StoppingPower::IntegrandSPEachShell, lowerbound, upperbound, Precious, T, ashell, 0.0, 0.0, 0.0, 0.0);
	}

	return SP_each;
}

double StoppingPower::SPFunction(double T)
{
	double SP = 0.0;
	
	double lowerbound = 0.0;
	double upperbound = 0.0;

	int shell = 0;
	for (shell = 0; shell < 9; shell++)
	{
		
		SP += SPEachShellFunction(T, shell);
	}

	return SP;
}