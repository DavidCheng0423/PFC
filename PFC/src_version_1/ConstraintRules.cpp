#include "ConstraintRules.h"
#include "Eta2.h"
#include "Epsilon1.h"
#include "Epsilon2.h"
#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include <iostream>
#include <vector>

using namespace std;

ConstrainRules::ConstrainRules():S1(0.0),S2(0.0),S3(0.0),Ivalue(0.0),MDK(0.0/(5.291772192e-11))
{
	cons_integralfuntion    = new IntegralFunction;
	cons_eta2               = new Eta2;
	cons_epsilon1           = new Epsilon1;
	cons_epsilon2           = new Epsilon2;
	cons_epsilon2outer      = new Epsilon2outershell;
}

ConstrainRules::~ConstrainRules()
{
	delete cons_integralfuntion;
	delete cons_epsilon1;
	delete cons_epsilon2;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
// SUM RULE 1
double ConstrainRules::IntegrandS1(double E,double a, double MomentumTran, double c,double d, double e, double f)
{
	
	double integrands1 = 0.0;
	double K = MomentumTran;
	double epsilon2E = cons_epsilon2->Epsilon2Function(E,K);
	integrands1 = E*epsilon2E;
	
	return integrands1;
}

double ConstrainRules::S1Function(double Emax, double K)
{
	S1 = 0.0;
	//S1 = integralfuntion->RombergIntegral(this, &ConstrainRules::IntegrandS1,0.0,Emax,1e-23,0.0e-3,0.0,0.0,0.0,0.0,0.0);
	S1 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::IntegrandS1,0.0,Emax,1e-8,0.0,K,0.0,0.0,0.0,0.0);
	return S1;

}

double ConstrainRules::IntegrandS1EachShell(double E,double K,int shell)
{
	double eachshell = 0.0;
	
	eachshell = cons_epsilon2->Epsilon2EachShell(E,K,shell);
	
	return eachshell;
}
double ConstrainRules::EEpsilon2(double E,double a, double MomentumTran, double c,double d, double e, double f)
{
	double eepsilon2 = 0.0;
	int shell = 0;
	shell = (int)a;
	double K = MomentumTran;
	eepsilon2 = E * IntegrandS1EachShell(E,K,shell);
	return eepsilon2;
}
void ConstrainRules::EachShell(double Emax, double K)
{
	S1eachshell.clear();
	double eachshellS1 = 0.0;
	double k = 0.0;
	int shell = 0;
	for (shell = 0;shell < 10; shell++)
	{
		k = (double)shell;
		//eachshell = integralfuntion->RombergIntegral(this, &ConstrainRules::IntegrandS1EachShell,0.0,Emax,1e-23,k,0.0,0.0,0.0,0.0,0.0);
		eachshellS1 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEpsilon2,0.0,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
		S1eachshell.push_back(eachshellS1);
	}
	
}

void ConstrainRules::S1EcutjEachShell(double Emax, double K)
{
	S1Ecutjeachshell.clear();
	double ecutjeachshellS1 = 0.0;
	double k = 0.0;
	int shell = 0;
	double Ecutj_K = 0.0;
	double tj = 0.0;
	double sj = 0.0;
	double ExponentPart = 0.0;
	for (shell = 0;shell < 10; shell++)
	{
		k = (double)shell;
		
		if (shell < 5)
		{
			ecutjeachshellS1 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEpsilon2,0.0,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
		}
		else if(shell == 9)
		{
			ecutjeachshellS1 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEpsilon2,0.0,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
		}
		else
		{
			Ecutj_K = cons_epsilon2outer->GetEcutj(K, shell-5);
			//Emax = Ecutj_K;
			tj = cons_epsilon2outer->Gettj(K, shell-5);
			sj = cons_epsilon2outer->Getsj(shell-5);
			ecutjeachshellS1 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEpsilon2,0.0,Ecutj_K,1e-8,k,K,0.0,0.0,0.0,0.0);
			ExponentPart = (tj/(sj-2)) * pow(Ecutj_K, (2 - sj));
			ecutjeachshellS1 += ExponentPart;
		}
		S1Ecutjeachshell.push_back(ecutjeachshellS1);
	}
}


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
//For check the difference between the numerical integration and the analyze of outer shells.

void ConstrainRules::S1ContributionFromExponent(double Emax, double Ecutj, double K)
{
	S1Drudeeachshell.clear();
	S1Numericaleachshell.clear();
	S1Analyticeachshell.clear();

	double drudeeachshellS1 = 0.0;
	double numericaleahcshellS1 = 0.0;
	double analyticeachshellS1 = 0.0;
	double k = 0.0;
	int shell = 0;
	double Ecutj_K = 0.0;
	double tj = 0.0;
	double sj = 0.0;
	double ExponentPart = 0.0;
	for (shell = 5;shell < 9; shell++)
	{
		k = (double)shell;

		
			Ecutj_K = cons_epsilon2outer->GetEcutj(K, shell-5);
			//Emax = Ecutj_K;
			tj = cons_epsilon2outer->Gettj(K, shell-5);
			sj = cons_epsilon2outer->Getsj(shell-5);
			drudeeachshellS1     = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEpsilon2,0.0,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
			numericaleahcshellS1 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEpsilon2,Ecutj_K,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
			analyticeachshellS1 = (tj/(sj-2)) * pow(Ecutj_K, (2 - sj));
			
		
		S1Drudeeachshell.push_back(drudeeachshellS1);
		S1Numericaleachshell.push_back(numericaleahcshellS1);
		S1Analyticeachshell.push_back(analyticeachshellS1);
	}
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
//SUM RULE 2

double ConstrainRules::IntegrandS2(double E,double a, double MomentumTran, double c,double d, double e, double f)
{
	double integrands2 = 0.0;

	double K = MomentumTran;
	integrands2 = cons_eta2->Eta2Function(E,K);
	integrands2 = E * integrands2;
	
	return integrands2;
}

double ConstrainRules::S2Function(double Emax, double K)
{
	S2 = 0.0;

	S2 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::IntegrandS2,0.0,Emax,1e-8,0.0,K,0.0,0.0,0.0,0.0);
	
	return S2;
}

double ConstrainRules::IntegrandS2EachShell(double E,double K,int shell)
{
	double eachshell = 0.0;
	
	eachshell = cons_eta2->Eta2EachShellFunction(E,K,shell);

	return eachshell;
}

double ConstrainRules::EEta2(double E,double a, double MomentumTran, double c,double d, double e, double f)
{
	double eeta2 = 0.0;
	int shell = 0;
	shell = (int)a;
	double K = MomentumTran;
	eeta2 = E * IntegrandS2EachShell(E, K,shell);
	
	return eeta2;
}

void ConstrainRules::S2EachShell(double Emax, double K)
{
	S2eachshell.clear();
	double eachshellS2 = 0.0;
	double k = 0.0;
	int shell = 0;
	
	for (shell = 0;shell < 10; shell++)
	{
		k = (double)shell;
		eachshellS2 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::EEta2,0.0,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
		S2eachshell.push_back(eachshellS2);
	}
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
//SUM RULE 3

double ConstrainRules::IntegrandS3(double E,double a, double MomentumTran, double c,double d, double e, double f)
{
	double integrands3 = 0.0;
	
	double K = MomentumTran;
	double epsilon1sum = cons_epsilon1->Epsilon1Function(E,K);
	//epsilon1sum += 1.0;
	double epsilon2sum = cons_epsilon2->Epsilon2Function(E,K);
	
	integrands3 = epsilon2sum/(pow(epsilon1sum, 2) + pow(epsilon2sum, 2));
	integrands3 = E *log(E)* integrands3;
	
	return integrands3;
}


double ConstrainRules::S3Function(double Emax, double K)
{
	S3 = 0.0;
	
	S3 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::IntegrandS3,0.0,Emax,1e-8,0.0,K,0.0,0.0,0.0,0.0);
	
	return S3;
}
double ConstrainRules::ELOGEEta2(double E,double a, double MomentumTran, double c,double d, double e, double f)
{
	double elogeeta2 = 0.0;
	elogeeta2 = log(E) * EEta2(E, a, MomentumTran, c, d, e, f);
	
	return elogeeta2;
}
void   ConstrainRules::S3EachShell(double Emax, double K)
{
	double eachshellS3 = 0.0;
	double k = 0.0;
	int shell = 0;
	
	for (shell = 0;shell < 10; shell++)
	{
		k = (double)shell;
		eachshellS3 = cons_integralfuntion->GaussAdaptiveBipartition(this, &ConstrainRules::ELOGEEta2,0.0,Emax,1e-8,k,K,0.0,0.0,0.0,0.0);
		S3eachshell.push_back(eachshellS3);
	}
}
double ConstrainRules::MeanExcEnergy(double Emax, double K)
{
	Ivalue = 0.0;
	
	Ivalue = exp(S3Function(Emax, K)/S2Function(Emax, K));
	
	return Ivalue;
}