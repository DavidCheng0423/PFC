#include "Epsilon2outershell.h"
#include "IntegralFunction.h"
#include "Epsilon2excitation.h"
#include <iostream>
#include <cmath>

#include <iostream>
#include <fstream>
#include <iomanip>

using namespace std;

Epsilon2outershell::Epsilon2outershell():PI(3.1415926535897932),Ep(21.46),a0(5.291772192e-11),Ry(13.606),
Precision(1e-5),ElectronMass(5.11e5),ProtonMass(9.38e8)
{
	double TEj[5]    = {10.79,  13.40,  16.85,  30.80, 539.00};
	double Trj[5]    = {27.50,  29.00,  15.00, 120.00, 220.00};
	double Tfj[5]    = {0.1760, 0.3150, 0.1500, 0.0780, 0.311};
	double TDeltaj[5]= {1.10,   0.60,   0.80,   1.00,   1.00};
	double Tsj[5]    = {4.48,   4.48,   4.48,   3.80,   4.48};
	double TEcutj[5] = {1.00e02,1.00e02,1.00e02,5.00e02,1.00e06};

	/*double TEj[5]    = {10.79,  13.39,  16.05,  32.30, 539.00};
	double Trj[5]    = {12.50,  16.10,  19.40, 95.00, 220.00};
	double Tfj[5]    = {0.3400, 0.3100, 0.2394, 0.1595, 0.311};
	double TDeltaj[5]= {1.16,   1.31,   0.55,   1.00,   1.00};
	double Tsj[5]    = {4.48,   4.48,   4.48,   3.80,   4.48};
	double TEcutj[5] = {1.00e02,1.00e02,1.00e02,5.00e02,1.00e06};*/

	Integralfunction = new IntegralFunction;
	epsilon2excitation = new Epsilon2excitation;

	int i=0;
	for (i=0; i<5; i++)
	{
		EJ[i] = TEj[i];
		DeltaJ[i]=TDeltaj[i];
		rJ[i] = Trj[i];
		fJ[i] = Tfj[i];
		sJ[i] = Tsj[i];
		EcutJ[i] = TEcutj[i];

	}
	for (i=0; i<5; i++)
	{
		double middlenumber = 0.0;
		double lowboundary = EJ[i] - DeltaJ[i];
		double upboundary = EJ[i] + DeltaJ[i];
		double Ecutj = EcutJ[i];
		double fj = fJ[i];
		double rj = rJ[i];
		double Ej = EJ[i];
		double Deltaj = DeltaJ[i];
		//middlenumber = Integralfunction->RombergIntegral(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
		middlenumber = Integralfunction->GaussAdaptiveBipartition(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
		middlenumber = Ep * Ep * middlenumber;
		tJ[i] = middlenumber / pow(EcutJ[i], -sJ[i]);
	}
}

Epsilon2outershell::~Epsilon2outershell()
{

}

//The derivative function refer to tj
double Epsilon2outershell::CalculatetJ(double omega, double Ecutj, double fj, double rj,double Ej,double Deltaj, double f)
{
	double calculatetJ = 0.0;
	calculatetJ = DrudeFunction(Ecutj, omega, fj, rj)*ThetaFunction(omega, Ecutj )*GaussianFunction(omega, Ej,Deltaj);
	return calculatetJ;
}

//The Drude function
double Epsilon2outershell::DrudeFunction(double E, double Ej, double fj, double rj)
{
	double drudeFuntion = 0.0;
	double rjE2 = rj*rj*E*E;
	double Ej2mE2 = Ej*Ej-E*E;
	drudeFuntion = (fj*rj*E)/(Ej2mE2*Ej2mE2+rjE2);
	return drudeFuntion;
}

//The momentum dependence of an outer ionization shell j consists of energy dispersion
double Epsilon2outershell::EjDispersion(double K, double Ej)
{
	double Ej_K = 0.0;
	Ej_K = Ej + Ry*K*a0*K*a0;
	return Ej_K;
}

//The Drude function depends on momentum transfer
double Epsilon2outershell::MDrudeFunction(double E,double K,  double Ej,double fj_k, double rj_k)
{
	double mDrudeFunction = 0.0;
	double Ej_k = EjDispersion(K, Ej);//Ej + Ry*K*a0*K*a0; 
	mDrudeFunction = DrudeFunction(E, Ej_k, fj_k, rj_k);
	return mDrudeFunction;
}

//The ThetaFunction is the Heaviside Step function
double Epsilon2outershell::ThetaFunction( double Omega,double E)
{
	double theta = 0;
	if (E > Omega)
	{
		theta = 1.0;
	} 
	else
	{
		theta = 0.0;
	}
	return theta;
}

//The Gaussian function
double Epsilon2outershell::GaussianFunction(double E, double Ej, double deltaj)
{
	double gaussianFunction = exp(-((E-Ej)*(E-Ej))/(2*deltaj*deltaj));
	return gaussianFunction;
}

//Momentum dependence of the optical oscillator ~fj(K)

double Epsilon2outershell::MDepfjdispersion(double K, double fj_0)
{
	double mdfj = 0.0;
	double sumexcMDfk = 0.0;
	double sumionfj = 0.0;
	double Ej = 0.0;
	double fj = 0.0;
	double rj = 0.0;
	double deltaj = 0.0;
	double EffOS[5] = {};
	double kshellfj = 0.0;
	sumexcMDfk = epsilon2excitation->SumMDfk(K);
	if (false)
	{
		int shell = 0;
		for (shell=0; shell<4; shell++)
		{
			Ej = EJ[shell];
			fj = fJ[shell];
			rj = rJ[shell];
			deltaj = DeltaJ[shell];
			EffOS[shell] = EffectiveOS(K, Ej, fj, rj, deltaj);
			sumionfj += EffOS[shell];
		}
		kshellfj = 0.1790;
		sumionfj += kshellfj;
	}
	//If MDflag = true, the program uses the new model; If MDflag = false, the program
	// will use the relation equation of Michael Dingfelder. Rad. Phy. and Che., 1998.
	bool MDflag = false;
	if (MDflag)
	{
		double realation = (1- sumexcMDfk)/sumionfj;
		mdfj = fj_0 * (1- sumexcMDfk)/sumionfj;
	} 
	else
	{
		double sumexcfk = epsilon2excitation->Sumfk();
		mdfj = fj_0 * (1- sumexcMDfk)/(1-sumexcfk);
	}
	return mdfj;
}

std::vector<double> Epsilon2outershell::GetfjK(double K)
{
	fjK.clear();
	double sumionfj = 0.0;
	double Ej = 0.0;
	double fj = 0.0;
	double rj = 0.0;
	double deltaj = 0.0;
	double EffOS = 0.0;
	int shell = 0;
	for (shell=0; shell<4; shell++)
	{
		Ej = EJ[shell];
		fj = fJ[shell];
		rj = rJ[shell];
		deltaj = DeltaJ[shell];
		EffOS = EffectiveOS(K, Ej, fj, rj, deltaj);
		fjK.push_back(EffOS);
		sumionfj += EffOS;
	}
	fjK.push_back(sumionfj);
	return fjK;

}

//Calculate the effective oscillator strength fj_k
double Epsilon2outershell::EffectiveOS(double K, double Ej, double fj, double rj, double deltaj)
{
	double effectiveOS = 0.0;
	double lowboundary = Ej - deltaj;
	double upboundary = Ej + deltaj;

	//effectiveOS = Integralfunction->RombergIntegral(this,&Epsilon2outershell::DerivativeEOS, lowboundary, upboundary,Precision,K,Ej,fj,rj,deltaj,0.0);
	effectiveOS = Integralfunction->GaussAdaptiveBipartition(this,&Epsilon2outershell::DerivativeEOS, lowboundary, upboundary,Precision,K,Ej,fj,rj,deltaj,0.0);
	return effectiveOS;
}
//The derivative function of the effective oscillator strength (EOS) function
double Epsilon2outershell::DerivativeEOS(double omega, double K, double Ej, double fj, double rj, double deltaj,double f)
{
	double derivativeEOS = 0.0;

	derivativeEOS = FjKEjFunction(K, omega, fj ,rj) * GaussianFunction(omega, Ej, deltaj);
	return derivativeEOS;
}


//The function of fj(K,Ej)
double Epsilon2outershell::FjKEjFunction(double K, double Ej, double fj, double rj)
{
	double fj_KEj = 0.0;
	//double Ka02 = K*a0*K*a0;
	double Ej_K = 0.0;
	double Ej2 = Ej*Ej;
	double rj2 = rj*rj;
	double Lamda = 0.0;

	Ej_K = EjDispersion(K, Ej);  //Ej + Ry*Ka02;

	double Ej_K2 = Ej_K * Ej_K;
	if ( rj > (2.0*Ej_K))        //rj > 2Ej(K)
	{
		Lamda = sqrt(rj2 - 4.0 * Ej_K2);
		fj_KEj = 2.0/PI*fj*(1.0/2.0*( atan(- (rj*Ej /(Ej_K2-Ej2))) + PI)
			+ 1.0/2.0 * (rj/Lamda * atan(Ej*Lamda/(Ej_K2+Ej2))));
	} 
	else if (rj <(2*Ej_K))       //rj < 2Ej(K)
	{
		Lamda = sqrt(4.0 * Ej_K2 - rj2);
		fj_KEj = 2.0/PI*fj*(1.0/2.0*( atan(- (rj*Ej /(Ej_K2-Ej2))) + PI)
			+ 1.0/4.0 * (rj/Lamda * log((Ej_K2 + Ej2 + Ej * Lamda)/(Ej_K2 + Ej2 - Ej * Lamda))));
	} 
	else                         //rj = 2Ej(K)
	{
		fj_KEj = 2.0/PI*fj*(1.0/2.0*( atan(- (rj*Ej /(Ej_K2-Ej2))) + PI)
			+ 1.0/2.0 * (rj*Ej/(Ej_K2 + Ej2)));
	}

	return fj_KEj;
}
//
double Epsilon2outershell::IntegrandEachShell(double omega, double E, double K, 
											  double Ej, double fj_k, double rj_k,double deltaj)
{
	double integrandEachShell = 0.0;
	// the ThetaFunction the second argument is the integrand variable.
	integrandEachShell = MDrudeFunction(E, K, omega, fj_k, rj_k) 
		* ThetaFunction(omega, E) * GaussianFunction(omega, Ej, deltaj);
	return integrandEachShell;
}

double Epsilon2outershell::EachShellEpsilon2outerFunction(double E, double K, int shell)
{
	if (shell >= 4)
	{
		throw("The shell number should be less than 4.");
	}
	double eachshell = 0.0;
	double Ecutj = 0.0;
	double FACTOR = 1.0;
	double tj = 0.0;
	double sj = 0.0;
	double lowboundary = EJ[shell] - DeltaJ[shell];
	double upboundary = EJ[shell] + DeltaJ[shell];

	double fj = fJ[shell];
	fj = MDepfjdispersion(K, fj);
	double rj = rJ[shell];
	double Ej = EJ[shell];
	double Deltaj = DeltaJ[shell];

	
 //....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	Ecutj = EcutJ[shell];
	Ecutj = Ecutj + Ry*K*a0*K*a0;
	if (E <= Ecutj)
	{
		//eachshell = Integralfunction->RombergIntegral(this, &Epsilon2outershell::IntegrandEachShell,lowboundary,upboundary,Precision,E,K,Ej,fj,rj,Deltaj);
		eachshell = Integralfunction->GaussAdaptiveBipartition(this, &Epsilon2outershell::IntegrandEachShell,lowboundary,upboundary,Precision,E,K,Ej,fj,rj,Deltaj);
		eachshell = Ep * Ep * eachshell;
	} 
	else
	{		
		/////////////////////////////////////////////////////////////
		bool tjflag = true;
		bool limitflag = true;
		double tjlowboundary = 0.0;
		double tjupboundary = 0.0;

		if (tjflag)
		{
			double middlenumber = 0.0;
			if (limitflag)
			{
				tjlowboundary = EJ[shell] - DeltaJ[shell] + Ry*K*a0*K*a0;
				tjupboundary = EJ[shell] + DeltaJ[shell] + Ry*K*a0*K*a0;
			} 
			else
			{
				tjlowboundary = EJ[shell] - DeltaJ[shell];
				tjupboundary = EJ[shell] + DeltaJ[shell];
			}
			//double Ecutj = EcutJ[shell]+ Ry*K*a0*K*a0;
			double fj = fJ[shell];
			double rj = rJ[shell];
			double Ej = EJ[shell]+ Ry*K*a0*K*a0;
			double Deltaj = DeltaJ[shell];
			//middlenumber = Integralfunction->RombergIntegral(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
			middlenumber = Integralfunction->GaussAdaptiveBipartition(this,&Epsilon2outershell::CalculatetJ, tjlowboundary,tjupboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
			middlenumber = Ep * Ep * middlenumber;
			tj = middlenumber / pow(Ecutj, -sJ[shell]);
		}
		else
		{
			tj = tJ[shell];
		}
		/////////////////////////////////////////////////////////////////////////////////

		sj = sJ[shell];
		eachshell = tj*pow(E, -sj)* FACTOR;
	}

	return eachshell;
}


//The contribution from outer ionization shells Epsilon2outerFunction
double Epsilon2outershell::Epsilon2outershellFunction(double E, double K)
{
	double epsilon2outer = 0.0;


	int k = 4;
	int shell = 0;
	for (shell = 0; shell < k; shell++)
	{
		epsilon2outer += EachShellEpsilon2outerFunction(E,K,shell);
	}
	epsilon2outer = epsilon2outer;
	return epsilon2outer;
}


//Get the Ecutj and tj (dependence function).
void Epsilon2outershell::GetEcutj_Kandtj_K()
{
	double K =0.0;
	double Kcount = 0.0;
	double tj =0.0;
	while (Kcount < 5.01)
	{
		K = Kcount/a0;
		std::ofstream outfile10("Ecutj&tj.txt",std::ios::out|std::ios::app); 
		int shell = 0;
		for (shell = 0; shell < 4; shell++)
		{
			double middlenumber = 0.0;
			double lowboundary = EJ[shell] - DeltaJ[shell] + Ry*K*a0*K*a0;
			double upboundary = EJ[shell] + DeltaJ[shell] + Ry*K*a0*K*a0;
			double Ecutj = EcutJ[shell]+ Ry*K*a0*K*a0;
			double fj = fJ[shell];
			double rj = rJ[shell];
			double Ej = EJ[shell]+ Ry*K*a0*K*a0;
			double Deltaj = DeltaJ[shell];
			//middlenumber = Integralfunction->RombergIntegral(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
			middlenumber = Integralfunction->GaussAdaptiveBipartition(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
			middlenumber = Ep * Ep * middlenumber;
			tj = middlenumber / pow(Ecutj, -sJ[shell]);

			outfile10//<<setprecision(3)<< scientific
				<< setw(18)                  << shell
				<< setw(18)                  << K*a0
				<< setw(18)                  << Ecutj
				<< setw(18)                  << tj
				<<endl;

		}
		outfile10.close();
		Kcount += 0.2;
	}

}

double Epsilon2outershell::GetEcutj(double K, int shell)
{
	double Ecutj = 0.0;
	Ecutj = EcutJ[shell]+ Ry*K*a0*K*a0;
	
	return Ecutj;
}

double Epsilon2outershell::Gettj(double K, int shell)
{
	double tj = 0.0;
	double middlenumber = 0.0;
	double lowboundary = EJ[shell] - DeltaJ[shell] + Ry*K*a0*K*a0;
	double upboundary = EJ[shell] + DeltaJ[shell] + Ry*K*a0*K*a0;
	double Ecutj = EcutJ[shell]+ Ry*K*a0*K*a0;
	double fj = fJ[shell];
	double rj = rJ[shell];
	double Ej = EJ[shell]+ Ry*K*a0*K*a0;
	double Deltaj = DeltaJ[shell];
	//middlenumber = Integralfunction->RombergIntegral(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
	middlenumber = Integralfunction->GaussAdaptiveBipartition(this,&Epsilon2outershell::CalculatetJ, lowboundary,upboundary,Precision,Ecutj,fj,rj,Ej,Deltaj,0.0) ;
	middlenumber = Ep * Ep * middlenumber;
	tj = middlenumber / pow(Ecutj, -sJ[shell]);
	
	return tj;
}

double Epsilon2outershell::Getsj(int shell)
{
	double sj =0.0;
	sj = sJ[shell];

	return sj;
}