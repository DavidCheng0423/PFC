#ifndef INTEGRALFUNCTION_H
#define INTEGRALFUNCTION_H 1

#include <iostream>
#include <cmath>

using namespace std;

class IntegralFunction
{
public:
	IntegralFunction();
	//IntegralFunction(T &){}
	~IntegralFunction();
	template <class T>

	inline double RombergIntegral(T *EPSI,double(T::*fun)(double ,double,double ,double ,double ,double,double), 
		double lowboundary, double upboundary, double precision,double a, double b, double c,double d, double e, double f)
	{
		double integralnumber = 0.0;
		double S[100];
		double h=upboundary-lowboundary;
		int n=1;
		S[0]=h*((EPSI->*fun)(lowboundary,a,b,c,d,e,f)/4.0+(EPSI->*fun)(upboundary,a,b,c,d,e,f)/4.0+(EPSI->*fun)((lowboundary+h/2.0),a,b,c,d,e,f)/2.0);//复化梯形公式
		S[1]=h*((EPSI->*fun)(lowboundary,a,b,c,d,e,f)/6.0+(EPSI->*fun)(upboundary,a,b,c,d,e,f)/6.0+(EPSI->*fun)((lowboundary+h/2.0),a,b,c,d,e,f)/1.5);//Simpson Formula
		int i = 0;
		for(i=2;fabs(S[i-2]-S[i-1])>precision;++i)
		{
			//Compute the trapezoid ,base
			h/=2.0;
			n<<=1;//分点数
			int j;
			double base=S[0]/h;
			double x=lowboundary+h/2.0;
			for(j=0;j<n;++j)
			{
				base+=(EPSI->*fun)(x,a,b,c,d,e,f);
				x+=h;
			}
			base=base*h/2.0;
			//计算外推加速值,T[0]->T[i]
			double k1=4.0/3.0,k2=1.0/3.0;
			for(j=0;j<i;++j)
			{
				double hand=k1*base-k2*S[j];
				S[j]=base;
				base=hand;
				k2=k2/(4.0*k1-k2);
				k1=k2+1.0;
			}
			S[i]=base;	
		}

		integralnumber =  S[i-1];
		return integralnumber;
	}

	template <class T>

	inline double GaussAdaptiveBipartition(T *ClassName, double (T::*fun)(double ,double,double ,double ,double ,double,double),
		double lowerboundary, double upperboundary,double precision,double a, double b, double c,double d, double e, double f)
	{
		double X[10] = {
			7.6526521133497334e-02,2.2778585114164508e-01,
			3.7370608871541956e-01,5.1086700195082710e-01,
			6.3605368072651503e-01,7.4633190646015079e-01,
			8.3911697182221882e-01,9.1223442825132591e-01,
			9.6397192727791379e-01,9.9312859918509492e-01
		};
		double W[10] = {
			1.5275338713072585e-01,1.4917298647260375e-01,
			1.4209610931838205e-01,1.3168863844917663e-01,
			1.1819453196151842e-01,1.0193011981724044e-01,
			8.3276741576704749e-02,6.2672048334109064e-02,
			4.0601429800386941e-02,1.7614007139152118e-02
		};
		double S[128] = {};
		double SN[128] = {};
		double L[128] = {};
		double LN[128] = {};
		double Tolerance = 1.0e-13;
		double CTolerance = 0.0;
		double ERR = 1.0e35;
		double H = upperboundary - lowerboundary;
		int NP = 10;
		int NP2 = 20;
		int NP4 = 40;

		if (precision > Tolerance)
		{
			CTolerance = precision;
		}
		else
		{
			CTolerance = Tolerance;
		}
		precision  = 0.01 * CTolerance;

		double A = 0.5 * (upperboundary - lowerboundary);
		double B = 0.5 * (upperboundary + lowerboundary);
		double C = 0.0;
		double D = 0.0;
		double SUM = 0.0;

		int i =0;

		for (i= 0; i < 10; i++)
		{
			C = A * X[i];
			D = D + W[i] * ((ClassName->*fun)((B+C),a,b,c,d,e,f)+(ClassName->*fun)((B-C),a,b,c,d,e,f));
		}
		SUM = D*A;

		// Adaptive bipartition scheme
		int ICALL = NP2;
		int LH = 1;
		S[0] = SUM;
		L[0] = 1.0;
		double H0 = 0.0;
		double ASUM = 0.0;
		int LHN = 0;

		while((ERR > CTolerance) /*|| (LHN == 0)*/)
		{
			H0 = H;
			H = 0.5* H;
			ASUM = SUM;
			LHN  = 0;
			for (i = 0; i < LH; i++)
			{
				double K = L[i];
				double SI= S[i];
				double XA = lowerboundary + (K - 1)*H0;
				double XB = XA + H;
				double XC = XA + H0;
				A = 0.5 * (XB - XA);
				B = 0.5 * (XB + XA);
				D = 0.0;
				int i2 = 0;
				for (i2 = 0; i2 < NP; i2++)
				{
					C = A * X[i2];
					D = D + W[i2]*((ClassName->*fun)((B+C),a,b,c,d,e,f)+(ClassName->*fun)((B-C),a,b,c,d,e,f));
				}
				double S1 = D * A;


				A = 0.5 * (XC - XB);
				B = 0.5 * (XC + XB);
				D = 0.0;
				int i3 = 0;
				for (i3 = 0; i3 < NP; i3++)
				{
					C = A*X[i3];
					D = D + W[i3] * ((ClassName->*fun)((B+C),a,b,c,d,e,f)+(ClassName->*fun)((B-C),a,b,c,d,e,f));
				}
				double S2 = D*A;


				ICALL = ICALL + NP4;
				double S12 = S1 + S2;
				SUM = SUM + S12 - SI;
				
				if (abs(S12 - SI) < Max((precision * abs(S12)),1.0e-35))
				{
					break;
				}
				LHN = LHN + 2;

				if (LHN > 128 || ICALL > 9999)
				{
					cout << "Low accuracy in integral" << endl;
					cout << "	lowerboundary: "<< lowerboundary 
						<< "	upperboundary: "<< upperboundary
						<< "	precision: "<< precision <<endl;
					cout << "SUM: " << SUM << "	ERR: "<< ERR << endl;
					return SUM;
				}
				else
				{
					SN[LHN-1] = S2;
					LN[LHN-1] = K + K;
					SN[LHN- 2] = S1;
					LN[LHN - 2] = LN[LHN-1] - 1;
				}
			}

			LH = LHN;
			int j = 0;
			for (j = 0; j < LH; j++)
			{
				S[j] = SN[j];
				L[j] = LN[j];
			}
			ERR = abs(SUM - ASUM)/Max(abs(SUM), 1.0e-35);
		}

		return SUM;
	}

	inline double Max(double a, double b)
	{
		double maximun = 0.0;
		if (a <= b)
		{
			maximun = b;
		} 
		else
		{
			maximun = a;
		}
		return maximun;
	}

private:
};
#endif