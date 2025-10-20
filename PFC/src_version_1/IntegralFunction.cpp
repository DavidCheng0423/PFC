#include "IntegralFunction.h"
#include <iostream>
#include <cmath>


using namespace std;

IntegralFunction::IntegralFunction()
{

}
IntegralFunction::~IntegralFunction()
{

}
/*
double IntegralFunction::RombergIntegral(double (*fun)(double ,double ,double ,double ,double ,double ,double),double lowboundary,
										 double upboundary,double precision,double a,double b,double c,double d,double e,double f )
{
	double integralnumber = 0.0;
	double T[100];
	double h=upboundary-lowboundary;
	int n=1;
	T[0]=h*(fun(lowboundary,a,b,c,d,e,f)/4.0+fun(upboundary,a,b,c,d,e,f)/4.0+fun((lowboundary+h/2.0),a,b,c,d,e,f)/2.0);//复化梯形公式
	T[1]=h*(fun(lowboundary,a,b,c,d,e,f)/6.0+fun(upboundary,a,b,c,d,e,f)/6.0+fun((lowboundary+h/2.0),a,b,c,d,e,f)/1.5);//Simpson Formula
	int i = 0;
	for(i=2;fabs(T[i-2]-T[i-1])>precision;++i)
	{
		//Compute the trapezoid ,base
		h/=2.0;
		n<<=1;//分点数
		int j;
		double base=T[0]/h;
		double x=lowboundary+h/2.0;
		for(j=0;j<n;++j)
		{
			base+=fun(x,a,b,c,d,e,f);
			x+=h;
		}
		base=base*h/2.0;
		//计算外推加速值,T[0]->T[i]
		double k1=4.0/3.0,k2=1.0/3.0;
		for(j=0;j<i;++j)
		{
			double hand=k1*base-k2*T[j];
			T[j]=base;
			base=hand;
			k2=k2/(4.0*k1-k2);
			k1=k2+1.0;
		}
		T[i]=base;
		integralnumber =  T[i-1];
	}

	return integralnumber;
}*/
