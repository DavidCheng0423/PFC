#include "Epsilon2excitation.h"
#include <iostream>
#include <cmath>

using namespace std;

Epsilon2excitation::Epsilon2excitation():epsilon2exc(0.0),PI(3.1415926535897932),Ep(21.46),a0(5.291772192e-11),Ry(13.606),
ElectronMass(5.11e5),ProtonMass(9.38e8)
{
	double TEk[5] = {8.27,  10.55,  12.65,  14.40,  16.70};
	double Trk[5] = {2.00,   2.70,   3.35,   3.40,   3.60};
	double Tfk[5] = {0.0120, 0.0243, 0.0255, 0.0240, 0.0235};

	/*
	double TEk[5] = {8.17,  10.13,  11.31,  12.91,  14.50};
	double Trk[5] = {1.62,   2.20,   2.10,   3.10,   3.90};
	double Tfk[5] = {0.01180, 0.02300, 0.01675, 0.0285, 0.02800};
	*/

	double Tak[5]    = {3.82,   2.47,   2.47,   3.01,   2.44};
	double Tbk[5]    = {0.0272, 0.0295, 0.0311, 0.0111, 0.0633};
	double Tck[5]    = {0.0980, 0.0750, 0.0740, 0.7650, 0.4250};
	int i=0;
	for (i=0; i<5; i++)
	{
		EK[i] = TEk[i];
		rK[i] = Trk[i];
		fK[i] = Tfk[i];
		aK[i] = Tak[i];
		bK[i] = Tbk[i];
		cK[i] = Tck[i];

	}
}

Epsilon2excitation::~Epsilon2excitation()
{
}

//The derivative Drude function
double Epsilon2excitation::DerivativeDrudeFunction(double E, double Ek, double fk, double rk)
{
	double rkE3 = rk*rk*rk*E*E*E;
	double rkE2 = rk*rk*E*E;
	double Ek2mE2 = Ek*Ek-E*E;  
	//double derivativeDrudefunction = (2*fk*rkE3)/((Ek2mE2*Ek2mE2+rkE2)*(Ek2mE2*Ek2mE2+rkE2));
	double derivativeDrudefunction = (2*fk*rkE3)/(pow((Ek2mE2*Ek2mE2+rkE2), 2.0));
	return derivativeDrudefunction;
}
// The momentum dependence fk dispersion
double Epsilon2excitation::FkDispersion(double K, double fk, double ak, double bk, double ck)
{
	double Fk_K = 0.0;
	double Ka02 = K*a0*K*a0;	//2015/3/9修改之前只是等于K*a0的错误
	Fk_K = fk * (exp(-ak*Ka02) + bk * Ka02 * exp(-ck*Ka02));
	//double K2 = K*K;//2015/3/8根据Michael1998年文章，应该与K相关
	//Fk_K = fk * (exp(-ak*K2) + bk * K2 * exp(-ck*K2));
	return Fk_K;
}

// Sum of the momentum dependence fk(K)
double Epsilon2excitation::SumMDfk(double K)
{
	double sumMDfk = 0.0;
	double fk = 0.0;
	double ak = 0.0;
	double bk = 0.0;
	double ck = 0.0;

	int shell = 0;
	for (shell = 0; shell < 5; shell++)
	{
		fk = fK[shell];
		ak = aK[shell];
		bk = bK[shell];
		ck = cK[shell];
		sumMDfk += FkDispersion(K,fk,ak,bk,ck);
	}
	return sumMDfk;

}

// Sum of the fk
double Epsilon2excitation::Sumfk()
{
	double sumfk = 0.0;
	double fk = 0.0;
	int shell = 0;
	for (shell = 0; shell < 5; shell++)
	{
		fk = fK[shell];
		sumfk += fk;
	}
	return sumfk;
}
//The derivative Drude function depends on momentum transfer
double Epsilon2excitation::MDerivativeDrudeFunction(double E, double Ek, double fk_0, double fk_k,double rk_k)
{
	double mderivativeDrudefunction = 0.0;
	bool ActiveFK = false;
	if (ActiveFK)	//另一种修正模型，目前尚未启用
	{
		mderivativeDrudefunction = Ep*Ep*(fk_k/fk_0)*DerivativeDrudeFunction(E, Ek ,fk_k, rk_k);
	} 
	else
	{
		mderivativeDrudefunction = Ep*Ep *DerivativeDrudeFunction(E, Ek ,fk_k, rk_k);
	}
	return mderivativeDrudefunction;
}

//The contribution from each shell
double Epsilon2excitation::EachShellEpsilon2excFunction(double E, double K,int shell)
{
	if (shell >= 5)
	{
		throw("The shell number should be less than 5.");
	}
	double eachshell = 0.0;

	double fk_k = 0.0;
	//double Ka02 = K*a0;
	
	double Ek = EK[shell];
	double fk_0 = fK[shell];
	double rk_k = rK[shell];
	double ak = aK[shell];
	double bk = bK[shell];
	double ck = cK[shell];

	fk_k = FkDispersion(K,fk_0,ak, bk,ck);	//fk_0 * (exp(-ak*Ka02) + bk * Ka02 * exp(-ck*Ka02))，修正fk_k到有动量转移的情况
	eachshell =	MDerivativeDrudeFunction(E,Ek,fk_0,fk_k,rk_k);
	
	return eachshell;	 
}

//The contribution from excitation Epsilon2excFuction
double Epsilon2excitation::Epsilon2excFunction(double E,double K)
{
	epsilon2exc = 0.0;
	
	int k = 5;
	int shell = 0;
	for (shell = 0; shell < k; shell++)
	{
		epsilon2exc += EachShellEpsilon2excFunction(E,K,shell);
	}

	return epsilon2exc;
}