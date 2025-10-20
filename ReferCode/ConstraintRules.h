#ifndef CONSTRAINTRULES_H 
#define CONSTRAINTRULES_H 1

#include "Eta2.h"
#include "Epsilon1.h"
#include "Epsilon2.h"
#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include <iostream>
#include <vector>

using namespace std;

class ConstrainRules
{
public:
	ConstrainRules();
	~ConstrainRules();
	double S1Function(double Emax, double K);
	
	double S2Function(double Emax, double K);
	double S3Function(double Emax, double K);
	double MeanExcEnergy(double Emax, double K);
	void   EachShell(double Emax, double K);
	void   S2EachShell(double Emax, double K);
	void   S3EachShell(double Emax, double K);
	void   S1EcutjEachShell(double Emax, double K);

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//For check the difference between the numerical integration and the analyze of outer shells.
	
	void   S1ContributionFromExponent(double Emax, double Ecutj, double K);

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	

	vector<double> GetS1EachShell(){return S1eachshell;}
	vector<double> GetS2EachShell(){return S2eachshell;}
	vector<double> GetS3EachShell(){return S3eachshell;}
	vector<double> GetS1EcutjEachShell(){return S1Ecutjeachshell;}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//For check the difference between the numerical integration and the analyze of outer shells.
	
	vector<double> GetS1DrudeEachShell(){return S1Drudeeachshell;}
	vector<double> GetS1NumericalEachShell(){return S1Numericaleachshell;}
	vector<double> GetS1AnalyticalEachShell(){return S1Analyticeachshell;}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

private:
	IntegralFunction   * cons_integralfuntion;
	Eta2               * cons_eta2;
	Epsilon1           * cons_epsilon1;
	Epsilon2           * cons_epsilon2;
	Epsilon2outershell * cons_epsilon2outer;
	
	double S1;

	std::vector<double> S3eachshell;
	std::vector<double> S2eachshell;
	std::vector<double> S1eachshell;
	std::vector<double> S1Ecutjeachshell;

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//For check the difference between the numerical integration and the analyze of outer shells.
	
	std::vector<double> S1Drudeeachshell;
	std::vector<double> S1Numericaleachshell;
	std::vector<double> S1Analyticeachshell;

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

	double S1Kshell;
	double S2;
	double S3;
	double Ivalue;

	double MDK;

public:
	double IntegrandS1(double E,double a, double b, double c,double d, double e, double f);
	double IntegrandS2(double E,double a, double b, double c,double d, double e, double f);
	double IntegrandS3(double E,double a, double b, double c,double d, double e, double f);
	double IntegrandS1EachShell(double E,double K,int a);
	double IntegrandS2EachShell(double E,double K,int a);
	double IntegrandS3EachShell(double E,double K,int a);
	double EEpsilon2(double E,double a, double b, double c,double d, double e, double f);
	double EEta2(double E,double a, double b, double c,double d, double e, double f);
	double ELOGEEta2(double E,double a, double b, double c,double d, double e, double f);
	
};


#endif