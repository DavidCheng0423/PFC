#ifndef LOADFILEDATA_H
#define LOADFILEDATA_H 1

#include <iostream>
#include <vector>

using namespace std;
class LoadFileData
{
public:
	LoadFileData();
	~LoadFileData();

	bool LoadData(void);
	// Get the data of Kinetic energy of the incident electron and Energy loss
	vector<vector<double>> GetKineticAndEnergyLoss(void);

private:
	//Parameter
	std::vector <std::vector <double>> components;
};
#endif