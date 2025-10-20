#include "IMFPs.h"
#include "DifferentialIMFP.h"
#include "IntegralFunction.h"
#include <iostream>

using namespace std;

IMFPs::IMFPs():Precious(1.0e-5)
{
	imfp_diffIMFP = new DifferentailIMFP;
	imfp_integralfunction = new IntegralFunction;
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
IMFPs::~IMFPs()
{
	delete imfp_diffIMFP;
	delete imfp_integralfunction;
}

/*
double IMFPs::IntegrandIMFPs(double E, double T, double b, double c,double d, double e, double f)
{
	double inte_imfps = 0.0;

	inte_imfps = imfp_diffIMFP->DiffIMFPFunction(E, T);

	return inte_imfps;
}*/




double IMFPs::IntegrandIMFPsEachShell(double E, double T, double ashell, double c,double d, double e, double f)
{
	double inte_imfp_each = 0.0;
	int shell = 0;
	shell = (int)ashell;

	if (ExchangeFlag)
	{
		inte_imfp_each = imfp_diffIMFP->DiffIMFPFEachShellWithEXC(T, E, shell);
	} 
	else
	{
		inte_imfp_each = imfp_diffIMFP->DiffIMFPFEachShellFunction(T, E, shell);
	}
	return inte_imfp_each;
}

double IMFPs::IMFPsEachShellFunction(double T, int shell)
{
	double imfp_each = 0.0;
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
			upperbound = T;//2015/3/7电子交换效应不涉及激发,删除upperbound = (T + EK[shell])/2.0;
		} 
		else
		{
			lowerbound = EJ[shell-5];//2014/7/6修改,数组指针错误EJ[shell]改为EJ[shell-5]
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
		imfp_each = 0.0;
	} 
	else
	{
		imfp_each = imfp_integralfunction->GaussAdaptiveBipartition(this,
			&IMFPs::IntegrandIMFPsEachShell, lowerbound, upperbound, Precious, T, ashell, 0.0, 0.0, 0.0, 0.0);
	}

	return imfp_each;
}

double IMFPs::IMFPsFunction(double T)
{
	double imfps = 0.0;
	
	double lowerbound = 0.0;
	double upperbound = 0.0;

	int shell = 0;
	for (shell = 0; shell < 9; shell++)
	{
		
		imfps += IMFPsEachShellFunction(T, shell);
	}

	return imfps;
}