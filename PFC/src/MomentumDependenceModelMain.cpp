#include "ConstraintRules.h"
#include "Eta2.h"
#include "Epsilon1.h"
#include "Epsilon2.h"
#include "DifferentialIMFP.h"
#include "IMFPs.h"
#include "StoppingPower.h"
#include "LoadFileData.h"
//#include "Loss.h"

//For check the difference between the numerical integration and the analyze of outer shells.
#include "Epsilon2outershell.h"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <vector>
#include <cmath>
#include <string>
#include <sstream>

using namespace std;

int main()
{
	//自动删除已有文件
	/*
	std::ofstream outfIMFP("IMFPCrossSection.txt",std::ios::out|std::ios::trunc);
	std::ofstream outfileSP("StoppingPower.txt",std::ios::out|std::ios::trunc);
	*/
	double Energy[80] = {
		1.00e00,2.00e00,4.00e00,6.00e00,7.00e00,
		7.20e00,7.40e00,7.60e00,7.80e00,8.00e00,
		8.20e00,8.40e00,8.60e00,8.80e00,9.00e00,
		9.20e00,9.40e00,9.60e00,9.80e00,1.00e01,
		1.04e01,1.08e01,1.12e01,1.16e01,1.20e01,
		1.24e01,1.28e01,1.32e01,1.36e01,1.40e01,
		1.44e01,1.48e01,1.52e01,1.56e01,1.60e01,
		1.64e01,1.68e01,1.72e01,1.76e01,1.80e01,
		1.84e01,1.88e01,1.92e01,1.96e01,2.00e01,
		2.10e01,2.20e01,2.30e01,2.40e01,2.50e01,
		2.60e01,2.70e01,2.80e01,2.90e01,3.00e01,
		3.20e01,3.40e01,3.60e01,3.80e01,4.00e01,
		4.20e01,4.40e01,4.60e01,4.80e01,5.00e01,
		5.20e01,5.40e01,5.60e01,5.80e01,6.00e01,
		6.40e01,6.80e01,7.20e01,7.60e01,8.00e01,
		8.40e01,8.80e01,9.20e01,9.60e01,1.00e02
		
		/* //156
		1.00e00,2.00e00,3.00e00,4.00e00,5.00e00,
		6.00e00,7.00e00,8.17e00,8.50e00,9.00e00,
		9.50e00,1.00e01,1.05e01,1.10e01,1.15e01,
		1.20e01,1.25e01,1.30e01,1.35e01,1.40e01,
		1.45e01,1.50e01,1.55e01,1.60e01,1.65e01,
		1.70e01,1.75e01,1.80e01,1.85e01,1.90e01,
		1.95e01,2.00e01,2.05e01,2.10e01,2.15e01,
		2.20e01,2.25e01,2.30e01,2.35e01,2.40e01,
		2.45e01,2.50e01,2.55e01,2.60e01,2.65e01,
		2.70e01,2.75e01,2.80e01,2.85e01,2.90e01,
		2.95e01,3.00e01,3.05e01,3.10e01,3.15e01,
		3.20e01,3.25e01,3.30e01,3.35e01,3.40e01,
		3.45e01,3.50e01,3.55e01,3.60e01,3.65e01,
		3.70e01,3.75e01,3.80e01,3.85e01,3.90e01,
		4.00e01,4.10e01,4.20e01,4.30e01,4.40e01,
		4.50e01,4.60e01,4.70e01,4.80e01,4.90e01,
		5.00e01,5.10e01,5.20e01,5.30e01,5.40e01,
		5.50e01,5.60e01,5.70e01,5.80e01,5.90e01,
		6.00e01,6.10e01,6.20e01,6.30e01,6.40e01,
		6.50e01,6.60e01,6.70e01,6.80e01,6.90e01,
		7.00e01,7.10e01,7.20e01,7.30e01,7.40e01,
		7.50e01,7.60e01,7.70e01,7.80e01,7.90e01,
		8.00e01,9.00e01,1.00e02,1.50e02,2.00e02,
		3.00e02,5.30e02,5.35e02,5.38e02,5.39e02,
		5.40e02,5.41e02,5.42e02,5.43e02,5.45e02,
		5.50e02,5.60e02,5.70e02,5.80e02,6.00e02,
		6.50e02,7.00e02,7.50e02,8.00e02,9.00e02,
		1.00e03,1.50e03,2.00e03,2.50e03,3.00e03,
		4.00e03,5.00e03,6.00e03,7.00e03,8.00e03,
		1.00e04,1.50e04,2.00e04,2.50e04,3.00e04,
		4.00e04,5.00e04,6.00e04,7.00e04,8.00e04,
		1.00e05 
		*/
	};
	double hp = 0.0;
	double hp1[10] = {};
	double Emax = 1e6;
	double sumS1 = 0.0;
	vector<double> eachshells1;
	vector<double> eachshells2;
	vector<double> eachshells3;
	vector<double> Ecutjeachshells1;
	double Normliz = 723.5;
	ConstrainRules * constraintrules = new ConstrainRules;
	Eta2     * Main_eta2     = new Eta2;
	Epsilon1 * Main_epsilon1 = new Epsilon1;
	Epsilon2 * Main_epsilon2 = new Epsilon2;
	DifferentailIMFP * Main_differentailIMFP = new DifferentailIMFP;
	IMFPs    * Main_IMFPs    = new IMFPs;
	StoppingPower * Main_SP  = new StoppingPower;
	double a0 = 5.291772192e-11;

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//IMFP

	double IMFPIncidentEnergy = 0.0;
	double ShellIMFPCrosssection = 0.0;
	//Energy of the incident Electron 
	//BTW 这些数据是为IMFP和SP准备的
	double IMFPT[65] = {8.000000e00,9.000000e00,1.000000e01,1.100000e01,1.200000e01,
		1.300000e01,1.400000e01,1.500000e01,1.600000e01,1.700000e01,
		1.800000e01,1.900000e01,2.000000e01,2.200000e01,2.400000e01,
		2.600000e01,2.800000e01,3.000000e01,3.100000e01,3.200000e01,
		3.220000e01,3.500000e01,4.000000e01,4.500000e01,5.000000e01,
		6.000000e01,7.000000e01,8.000000e01,9.000000e01,1.000000e02,
		1.250000e02,1.500000e02,1.750000e02,2.000000e02,2.500000e02,
		3.000000e02,3.500000e02,4.000000e02,4.500000e02,5.000000e02,
		5.397000e02,5.450000e02,6.000000e02,7.000000e02,8.000000e02,
		9.000000e02,1.000000e03,2.000000e03,3.000000e03,4.000000e03,
		5.000000e03,6.000000e03,7.000000e03,8.000000e03,9.000000e03,
		1.000000e04,2.000000e04,3.000000e04,4.000000e04,5.000000e04,
		6.000000e04,7.000000e04,8.000000e04,9.000000e04,1.000000e05};
	// 	            ,
	// 				1.100000e05,1.200000e05,1.300000e05,1.400000e05,1.500000e05,
	// 				1.600000e05,1.700000e05,1.800000e05,1.900000e05,2.000000e05,
	// 				3.000000e05,4.000000e05,5.000000e05,6.000000e05,7.000000e05,
	// 				8.000000e05,9.000000e05,1.000000e06};

	//计算IMFP宏观截面
	bool IMFPActive = false;
	if (IMFPActive)
	{
		int IMFPshell = 0;
		int Tcount    = 0;

		std::ofstream outfIMFP("IMFPCrossSection.txt",std::ios::out);
		IMFPIncidentEnergy = 8.0;
		while (Tcount < 65)
		{
			IMFPIncidentEnergy = IMFPT[Tcount];
			cout << IMFPIncidentEnergy << endl;
			outfIMFP <<setprecision(6)<< scientific
				<< setw(14) << IMFPIncidentEnergy;
			for (IMFPshell = 0; IMFPshell < 10; IMFPshell++)
			{
				ShellIMFPCrosssection = Main_IMFPs->IMFPsEachShellFunction(IMFPIncidentEnergy, IMFPshell);
				outfIMFP << setw(14) << ShellIMFPCrosssection;
			}
			outfIMFP << endl;
			Tcount++;
		}

		outfIMFP.close();
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//计算Stopping Power
	double SPIncidentEnergy = 0.0;
	double ShellSP = 0.0;
	bool SPActive = false;
	if (SPActive)
	{
		int SPshell = 0;
		int Tcount    = 0;

		std::ofstream outfileSP("StoppingPower.txt",std::ios::out);
		SPIncidentEnergy = 8.0;
		while (Tcount < 65)
		{
			SPIncidentEnergy = IMFPT[Tcount];
			cout << SPIncidentEnergy << endl;
			outfileSP <<setprecision(6)<< scientific
				<< setw(14) << SPIncidentEnergy;
			for (SPshell = 0; SPshell < 10; SPshell++)
			{
				ShellSP = Main_SP->SPEachShellFunction(SPIncidentEnergy, SPshell);
				outfileSP << setw(14) << ShellSP;
			}
			outfileSP << endl;
			Tcount++;
		}

		outfileSP.close();
	}
	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//计算微分截面
	bool DIMFPActive = false;
	if (DIMFPActive)
	{
		LoadFileData *Main_loadfieldata = new LoadFileData;
		Main_loadfieldata->LoadData();
		vector<vector<double>> kineticAndenergyl;
		kineticAndenergyl = Main_loadfieldata->GetKineticAndEnergyLoss();
		vector<double>::size_type maxKinetic(kineticAndenergyl[0].size());
		double DKineticEnergy = 0.0;
		double DEnergyLoss    = 0.0;
		vector<double>::size_type row(0);
		int Dshell = 0;

		double ShellDiffCrossSection = 0.0;

		std::ofstream outfDIMFP("DiffrentialCrossSection.txt",std::ios::out);
		//outfDIMFP.close();
		while (row < maxKinetic)
		{
			DKineticEnergy = kineticAndenergyl[0][row];
			DEnergyLoss    = kineticAndenergyl[1][row];

			outfDIMFP <<setprecision(6)<< scientific
				<< setw(14) << DKineticEnergy 
				<< setw(14) << DEnergyLoss;
			for (Dshell = 0; Dshell < 10; Dshell++)
			{
				ShellDiffCrossSection = Main_differentailIMFP->DiffIMFPFEachShellFunction(DKineticEnergy, DEnergyLoss, Dshell);
				outfDIMFP<<setw(14) << ShellDiffCrossSection;
			}
			outfDIMFP << endl;

			row++;
		}
		outfDIMFP.close();
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//计算带电子交换效应修正的微分截面
	bool DIMFPWithExc = false;
	if (DIMFPWithExc)
	{
		LoadFileData *Exc_Main_loadfieldata = new LoadFileData;
		Exc_Main_loadfieldata->LoadData();
		vector<vector<double>> EXC_ineticAndenergyl;
		EXC_ineticAndenergyl = Exc_Main_loadfieldata->GetKineticAndEnergyLoss();
		vector<double>::size_type maxKinetic(EXC_ineticAndenergyl[0].size());
		double EXC_DKineticEnergy = 0.0;
		double EXC_DEnergyLoss    = 0.0;
		vector<double>::size_type EXC_row(0);
		int EXC_Dshell = 0;

		double EXC_ShellDiffCS = 0.0;

		std::ofstream outfDIMFPX("DiffrentialCrossSectionWithExc.txt",std::ios::out);
		//outfDIMFPX.close();
		while (EXC_row < maxKinetic)
		{
			EXC_DKineticEnergy = EXC_ineticAndenergyl[0][EXC_row];
			EXC_DEnergyLoss    = EXC_ineticAndenergyl[1][EXC_row];

			outfDIMFPX <<setprecision(6)<< scientific
				<< setw(14) << EXC_DKineticEnergy 
				<< setw(14) << EXC_DEnergyLoss;
			for (EXC_Dshell = 0; EXC_Dshell < 10; EXC_Dshell++)
			{
				EXC_ShellDiffCS = Main_differentailIMFP->DiffIMFPFEachShellWithEXC(EXC_DKineticEnergy, EXC_DEnergyLoss, EXC_Dshell);
				outfDIMFPX<<setw(14) << EXC_ShellDiffCS;
			}
			outfDIMFPX << endl;

			EXC_row++;
		}
		outfDIMFPX.close();
	}


	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//计算光学数据模型
	bool OpticalActive = true;
	if (OpticalActive)
	{
		double energy = 0.0;
		double eps1 = 0.0;
		double eps2 = 0.0;
		double eta2 = 0.0;
		std::ofstream outfile("Fit.txt",std::ios::out);
		outfile.close();
		std::ofstream outfile1("FitEpsion2.txt",std::ios::out);
		outfile1.close();
		std::ofstream outfEta2("FitEta2.txt",std::ios::out);
		outfEta2.close();
		int IANZ = 80;	//与Energy数量联立
		int i = 0;
		int j = 0;
		int s1shellNumber = 0;
		int s2shellNumber = 0;
		int s3shellNumber = 0;

		double sum2 = 0.0;
		double sum3 = 0.0;
		for (i = 0; i < IANZ; i++)
		{
			energy = Energy[i];
			eps1 = Main_epsilon1->Epsilon1Function(energy,0.0);
			eps2 = Main_epsilon2->Epsilon2Function(energy,0.0);
			eta2 = Main_eta2->Eta2Function(energy,0.0);
			std::ofstream outfile("Fit.txt",std::ios::out|std::ios::app); 
			outfile<<setprecision(8)<< scientific 
				<< setw(17)                 << energy 
				<< setw(17)                  << eps1
				<< setw(17)                  << eps2
				<< setw(17)                  << eta2
				<< endl;
			outfile.close();
		}
		for (i = 0; i < IANZ; i++)
		{
			energy = Energy[i];
			std::ofstream outfile1("FitEpsion2.txt",std::ios::out|std::ios::app); 
			outfile1<<setprecision(6)<< scientific
				<< setw(14)                  << energy;

			for (j = 0; j < 10; j++)
			{
				hp = Main_epsilon2->Epsilon2EachShell(energy,0.0,j);
				outfile1<< setw(14)                  << hp;
			}

			outfile1<< endl;
			outfile1.close();
		}

		for (i = 0; i < IANZ; i++)
		{
			energy = Energy[i];
			std::ofstream outfEta2("FitEta2.txt",std::ios::out|std::ios::app); 
			outfEta2<<setprecision(6)<< scientific
				<< setw(14)                  << energy;
			//outfile1.close();	


			for (j = 0; j < 10; j++)
			{
				hp = Main_eta2->Eta2EachShellFunction(energy,0.0,j);
				outfEta2 << setw(14)                 << hp;
			}
			outfEta2<< endl;
			outfEta2.close();
		}
		//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....	
		// Calculate the Sum rules

		constraintrules->EachShell(Emax, 0.0);	//Emax用来模拟无穷大，是1E6
		eachshells1 = constraintrules->GetS1EachShell();
		s1shellNumber = eachshells1.size();

		sumS1 = constraintrules->S1Function(Emax, 0.0);
		sumS1 /= Normliz;

		constraintrules->S2EachShell(Emax, 0.0);
		eachshells2 = constraintrules->GetS2EachShell();
		s2shellNumber = eachshells2.size();

		sum2 = constraintrules->S2Function(Emax, 0.0);
		sum2 /= Normliz;

		constraintrules->S3EachShell(Emax, 0.0);
		eachshells3 = constraintrules->GetS3EachShell();
		s3shellNumber = eachshells3.size();

		sum3 = constraintrules->S3Function(Emax, 0.0);
		sum3 /= Normliz;
		
		double Ivalue = exp(sum3/sum2);
		
		double S1EachShellSUM = 0.0;
		double S2EachShellSUM = 0.0;
		double S3EachShellSUM = 0.0;
		double S1Excitation = 0.0;
		double S1Ionization = 0.0;


		double shellNumber = 10;

		for (i = 0; i < shellNumber; i++)
		{
			cout<<"shell:   "<< i << "  "
				<<setiosflags(ios::fixed)<< setprecision(10)<< setw(15)<< eachshells1[i] 
			<< setw(15)<< eachshells2[i]
			<< setw(15)<< eachshells3[i]<< endl;
			S1EachShellSUM += eachshells1[i];
			S2EachShellSUM += eachshells2[i];
			S3EachShellSUM += eachshells3[i];
		}
		for (i = 0; i < 5; i++)
		{
			S1Excitation += eachshells1[i];
			S1Ionization += eachshells1[i+5];
		}

		//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

		cout << "sumS1:  "  << sumS1 
			<< setw(15) << S1EachShellSUM/Normliz << endl;
		cout << "sum2:   " << sum2
			<< setw(15)<< S2EachShellSUM/Normliz<< endl;
		cout << "sum3:   " << sum3 
			<< setw(15)<< S3EachShellSUM/Normliz<< endl;
		cout << "Ivalue: " << Ivalue 
			<< setw(15)<< exp(S3EachShellSUM/S2EachShellSUM) << endl; 

		cout << "S1 SUM RULE (SHELLS)"<< endl;

		cout << "EXCITATIONS" << endl;

		cout << S1Excitation/Normliz << "  "<< eachshells1[0]/Normliz << "  " 
			<< eachshells1[1]/Normliz<< "  " << eachshells1[2]/Normliz<< "  " 
			<< eachshells1[3]/Normliz<< "  " << eachshells1[4]/Normliz<< endl;

		cout << "IONIZATIONS" << endl;

		cout << S1Ionization/Normliz << "  "<< eachshells1[5]/Normliz << "  " 
			<< eachshells1[6]/Normliz<< "  " << eachshells1[7]/Normliz<< "  " 
			<< eachshells1[8]/Normliz<< "  " << eachshells1[9]/Normliz<< endl;

		cout << "S2 SUM RULE (SHELLS)"<<endl;

		cout << eachshells2[0]/Normliz << "  " << eachshells2[1]/Normliz<< "  " 
			<< eachshells2[2]/Normliz<< "  " << eachshells2[3]/Normliz<< "  " 
			<< eachshells2[4]/Normliz<< endl;

		cout << eachshells2[5]/Normliz << "  " << eachshells2[6]/Normliz<< "  " 
			<< eachshells2[7]/Normliz<< "  " << eachshells2[8]/Normliz<< "  " 
			<< eachshells2[9]/Normliz<< endl;

		cout << "S3 SUM RULE (SHELLS)"<<endl;

		cout << eachshells3[0]/Normliz << "  " << eachshells3[1]/Normliz<< "  " 
			<< eachshells3[2]/Normliz<< "  " << eachshells3[3]/Normliz<< "  " 
			<< eachshells3[4]/Normliz<< endl;

		cout << eachshells3[5]/Normliz << "  " << eachshells3[6]/Normliz<< "  " 
			<< eachshells3[7]/Normliz<< "  " << eachshells3[8]/Normliz<< "  " 
			<< eachshells3[9]/Normliz<< endl;
		
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//S1 sum rule only use numerical method
	bool SumRule1Num = false;
	if (SumRule1Num)
	{
		double EmaxK = 0.0;
		double EmaxKcount = 0.0;
		double S1Emaxsum = 0.0;
		int EmaxShell = 0;
		int s1EmaxshellNumber = 0;
		std::vector<double> Emaxeachshells1;
		std::ofstream outfile11("EmaxS1.txt",std::ios::out);
		outfile11<<setprecision(12);
		while (EmaxKcount < 5.01)
		{
			EmaxK = EmaxKcount/a0;
			outfile11 << "MT: " << EmaxKcount << endl;
			constraintrules->EachShell(Emax,EmaxK);
			Emaxeachshells1 = constraintrules->GetS1EachShell();
			s1EmaxshellNumber = Emaxeachshells1.size();

			S1Emaxsum = 0.0;

			for (EmaxShell = 0; EmaxShell < s1EmaxshellNumber; EmaxShell++)
			{
				outfile11//<< setw(2)                  << EmaxShell
					<< setw(18)                  << Emaxeachshells1[EmaxShell] << endl;
				S1Emaxsum += Emaxeachshells1[EmaxShell];
			}
			outfile11 << setw(14) << S1Emaxsum/Normliz << endl;

			EmaxKcount += 0.2;
		}
		outfile11.close();
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//S1 sum rule with numerical and analytic method
	bool SumRule1Flag = false;
	if (SumRule1Flag)
	{
		double K = 0.0;
		double Kcount = 0.0;
		double S1Ecutjsum = 0.0;
		int EcutjShell = 0;
		int s1EcutjshellNumber = 0;
		std::ofstream outfile12("EcutjS1.txt",std::ios::out);
		outfile12<<setprecision(12);
		while (Kcount < 5.01)
		{
			K = Kcount/a0;
			outfile12 << "MT: " << Kcount << endl;
			constraintrules->S1EcutjEachShell(Emax,K);
			Ecutjeachshells1 = constraintrules->GetS1EcutjEachShell();
			s1EcutjshellNumber = Ecutjeachshells1.size();

			S1Ecutjsum = 0.0;

			for (EcutjShell = 0; EcutjShell < s1EcutjshellNumber; EcutjShell++)
			{
				outfile12//<< setw(2)                  << EcutjShell
					<< setw(18)                  << Ecutjeachshells1[EcutjShell] << endl;
				S1Ecutjsum += Ecutjeachshells1[EcutjShell];
			}
			outfile12 << setw(14) << S1Ecutjsum/Normliz << endl;

			Kcount += 0.2;
		}
		outfile12.close();
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//S2 sum rule only use numerical method	
	bool S2Active = false;
	if (S2Active)
	{
		double S2EmaxK = 0.0;
		double S2EmaxKcount = 0.0;
		double S2Emaxsum = 0.0;
		int S2EmaxShell = 0;
		int s2EmaxshellNumber = 0;
		std::vector<double> Emaxeachshells2;
		std::ofstream outfile13("EmaxS2.txt",std::ios::out);
		outfile13<<setprecision(12);
		while (S2EmaxKcount < 5.01)
		{
			S2EmaxK = S2EmaxKcount/a0;
			outfile13 << "MT: " << S2EmaxKcount << endl;
			constraintrules->S2EachShell(Emax,S2EmaxK);
			Emaxeachshells2 = constraintrules->GetS2EachShell();
			s2EmaxshellNumber = Emaxeachshells2.size();

			S2Emaxsum = 0.0;

			for (S2EmaxShell = 0; S2EmaxShell < s2EmaxshellNumber; S2EmaxShell++)
			{
				outfile13//<< setw(2)                  << S2EmaxShell
					<< setw(18)                  << Emaxeachshells2[S2EmaxShell] << endl;
				S2Emaxsum += Emaxeachshells2[S2EmaxShell];
			}
			outfile13 << setw(14) << S2Emaxsum/Normliz << endl;

			S2EmaxKcount += 0.2;
		}
		outfile13.close();	
	}


	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//Epsilon1

	bool Epsilon1Flag = false;
	if (Epsilon1Flag)
	{
		double eps1Energy = 0.0;
		double eps1K = 0.0;
		double eps1Kcount = 0.0;
		double eps1epsilon1 = 0.0;
		double eps1kshell = 1.0;
		std::ofstream outfEps1("Eps1with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out);
		outfEps1.close();

		while (eps1Kcount <= 5.01)
		{
			std::ofstream outfEps1("Eps1with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out|std::ios::app); 
			outfEps1<<setprecision(6)<< scientific
				<< setw(14)                  << " MTrans_is:" << eps1Kcount << endl;
			eps1K =  eps1Kcount/a0;
			eps1Energy = 1.0;
			eps1kshell = 1.0;
			while (eps1Energy <= 10000.1)
			{

				eps1epsilon1 = Main_epsilon1->Epsilon1Function(eps1Energy, eps1K);
				//eps1kshell = Main_epsilon1->Epsilon1EachShell(eps1Energy, eps1K,9);
				outfEps1 << eps1Energy
					//<< setw(14)                 << eps1epsilon1 
					<< setw(14)                 << eps1kshell << endl;

				if (eps1Energy < 600.0)
				{
					eps1Energy += 1.0;
				} 
				else if (eps1Energy < 1000.0)
				{
					eps1Energy += 10.0;
				} 
				else
				{
					eps1Energy += 100.0;
				}
			}
			// 		for (eps1Energy = 0.0;eps1Energy <= 10000.1;eps1Energy++)
			// 		{
			// 			double eps1E = eps1Energy;
			// 			eps1epsilon1 = Main_epsilon1->Epsilon1Function(eps1E, eps1K);
			// 			outfEps1 << setw(14)                 << eps1epsilon1 << endl;
			// 		}
			outfEps1.close();
			eps1Kcount += 0.2;
		}
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//Epsilon2

	bool Epsilon2Flag = false;
	if (Epsilon2Flag)
	{
		double eps2Energy = 0.0;
		double eps2K = 0.0;
		double eps2Kcount = 0.0;
		double eps2epsilon2 = 0.0;
		std::ofstream outfEps2("Eps2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out);
		outfEps2.close();

		while (eps2Kcount <= 5.01)
		{
			std::ofstream outfEps2("Eps2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out|std::ios::app); 
			outfEps2<<setprecision(6)<< scientific
				<< setw(14)                  << "  MTrans_is:" << eps2Kcount << endl;
			eps2K =  eps2Kcount/a0;

			eps2Energy = 1.0;
			while (eps2Energy <= 10000.1)
			{

				eps2epsilon2 = Main_epsilon2->Epsilon2Function(eps2Energy, eps2K);
				outfEps2<< eps2Energy
					<< setw(14)                 << eps2epsilon2 << endl;

				if (eps2Energy < 600.0)
				{
					eps2Energy += 1.0;
				} 
				else if (eps2Energy < 1000.0)
				{
					eps2Energy += 10.0;
				} 
				else
				{
					eps2Energy += 100.0;
				}
			}
			// 		for (eps2Energy = 0.0;eps2Energy <= 10000.1;eps2Energy++)
			// 		{
			// 			double eps2E = eps2Energy;
			// 			eps2epsilon2 = Main_epsilon2->Epsilon2Function(eps2E, eps2K);
			// 			outfEps2 << setw(14)                 << eps2epsilon2 << endl;
			// 		}
			outfEps2.close();
			eps2Kcount += 0.2;
		}
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//Epsilon2 Energy with exponent form

	bool Eps2EWithExp = false;
	if (Eps2EWithExp)
	{
		double eps2ExpEnergy = 0.0;
		double eps2ExpK = 0.0;
		double eps2ExpKcount = 0.0;
		double eps2Expepsilon2 = 0.0;
		double eps2ExpEnergyCou = 0.0;
		std::ofstream outfile16("Eps2with_EnergyExpForm.txt",std::ios::out);
		outfile16.close();

		while (eps2ExpKcount <= 5.01)
		{
			std::ofstream outfile16("Eps2with_EnergyExpForm.txt",std::ios::out|std::ios::app); 
			outfile16<<setprecision(6)<< scientific
				<< setw(14)                  << "  MTrans_is:" << eps2ExpKcount << endl;
			eps2ExpK =  eps2ExpKcount/a0;

			eps2ExpEnergy = 1.0;
			eps2ExpEnergyCou = 0.0;
			while (eps2ExpEnergy <= 10000.1)
			{

				eps2Expepsilon2 = Main_epsilon2->Epsilon2Function(eps2ExpEnergy, eps2ExpK);
				outfile16<< eps2ExpEnergy
					<< setw(14)                 << eps2Expepsilon2 << endl;
				eps2ExpEnergyCou += 0.01;
				eps2ExpEnergy = pow(10.0, eps2ExpEnergyCou);

			}

			outfile16.close();
			eps2ExpKcount += 0.2;
		}
	}
	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//Eta2
	bool Eta2Flag = false;
	if (Eta2Flag)
	{
		double Eta2Energy = 0.0;
		double Eta2K = 0.0;
		double Eta2Kcount = 0.0;
		double Eta2eta2 = 0.0;

		std::ofstream OutEta2MT("Eta2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out);
		OutEta2MT.close();

		/*
		while (Eta2Kcount <= 5.01)
		{
			std::ofstream OutEta2MT("Eta2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out|std::ios::app); 
			OutEta2MT<<setprecision(6)<< scientific
				<< setw(14)                  << "  MTrans_is:" << Eta2Kcount << endl;
			Eta2K =  Eta2Kcount/a0;
			*/
		double HayashiK[16]={0.69, 0.85, 1.02, 1.18, 
							 1.34, 1.50, 1.81, 1.96,
							 2.11, 2.25, 2.39, 2.52,
							 2.79, 3.02, 3.42, 3.59};
		int kk = 0;
		while (kk < 16)
		{
			std::ofstream OutEta2MT("Eta2with_ET_0.0to10KeV_MT_0.0to5.0withEcutjdispersion.txt",std::ios::out|std::ios::app); 
			OutEta2MT<<setprecision(6)<< scientific
				<< setw(14)                  << "  MTrans_is:" << HayashiK[kk] << endl;
			Eta2K =  HayashiK[kk]/a0;

			Eta2Energy = 0.5;
			//while (Eta2Energy <= 10000.1)
			while (Eta2Energy <= 102.6)
			{

				Eta2eta2 = Main_eta2->Eta2Function(Eta2Energy, Eta2K);
				OutEta2MT << Eta2Energy
					<< setw(14)                 << Eta2eta2 << endl;

				if (Eta2Energy < 600.0)
				{
					//Eta2Energy += 1.0;
					Eta2Energy += 0.5;
				} 
				else if (Eta2Energy < 1000.0)
				{
					Eta2Energy += 10.0;
				} 
				else
				{
					Eta2Energy += 100.0;
				}
			}
			// 		for (Eta2Energy = 0.0; Eta2Energy <= 600.1; Eta2Energy++)
			// 		{
			// 			double Eta2E = Eta2Energy;
			// 			Eta2eta2 = Main_eta2->Eta2Function(Eta2E, Eta2K);
			// 			OutEta2MT << setw(14)                 << Eta2eta2 << endl;
			// 		}
			OutEta2MT.close();

			kk += 1;
		}
		/*
			Eta2Kcount += 0.2;
		}
		*/
	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//For check the difference between the numerical integration and the analyze of outer shells.
// 	bool ComparaNumAndAnalyze = false;
// 	if (ComparaNumAndAnalyze)
// 	{
// 		Epsilon2outershell *Main_epsilon2outershell = new Epsilon2outershell;
// 		// 	Main_epsilon2outershell->GetEcutj_Kandtj_K();
// 
// 		//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
// 		std::vector<double> FourshellfjK;
// 		double FKcount = 0.0;
// 		double FK =0.0;
// 
// 		std::ofstream outfComp("fjKwithMomentumTransfer.txt",std::ios::out);
// 		//outfComp.close()
// 		while (FKcount < 5.01)
// 		{
// 			FK = FKcount/a0;
// 			FourshellfjK = Main_epsilon2outershell->GetfjK(FK);
// 			outfComp << setw(14)                  << "  MTrans_is:" << FKcount << endl;
// 
// 			int fjKshell = 0;
// 			for (fjKshell = 0; fjKshell < 5; fjKshell++)
// 			{
// 				outfComp << setw(14) << FourshellfjK[fjKshell]
// 				<< endl;
// 			}
// 			FKcount += 0.2;
// 		}
// 		outfComp.close();
// 	}

	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	//Eta2 momentum transfer value from Hayashi data
	bool sEta2Flag = false;
	double MomeTran[17]= {0.0, 0.69, 0.85, 1.02, 1.18, 1.34, 1.5, 1.81, 1.96, 2.11, 2.25, 2.39, 2.52, 2.79, 3.02, 3.42, 3.59};
	if (sEta2Flag)
	{
		double sEta2Energy = 0.0;
		double sEta2K = 0.0;
		double sEta2Kcount = 0.00;
		double sEta2eta2 = 0.0;

		std::ofstream sOutEta2MT("Eta2with_ET_0.3to199.5eV_MT_0.69to3.59withEcutjdispersion.txt",std::ios::out|std::ios::trunc);
		sOutEta2MT.close();
		int knumber = 0;
		while (knumber < 17)
		{
			sEta2Kcount = MomeTran[knumber];
			std::ofstream sOutEta2MT("Eta2with_ET_0.3to199.5eV_MT_0.69to3.59withEcutjdispersion.txt",std::ios::out|std::ios::app); 
			sOutEta2MT<<setprecision(3)<< scientific
				<< setw(12)                  << "  MTrans_is:" << sEta2Kcount << endl;

			sEta2K =  sEta2Kcount/a0;

			sEta2Energy = 0.5;
			while (sEta2Energy <= 199.5)
			{

				sEta2eta2 = Main_eta2->Eta2Function(sEta2Energy, sEta2K);
				sOutEta2MT << sEta2Energy
					<< setw(12)                 << sEta2eta2 << endl;

				sEta2Energy += 0.5;
			}

			sOutEta2MT.close();
			knumber++;
		}
	}
	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....


	//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....
	system("pause");
	return 0;
}