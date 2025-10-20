#include "LoadFileData.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>

using namespace std;

LoadFileData::LoadFileData()
{

}

LoadFileData::~LoadFileData()
{
}

bool LoadFileData::LoadData(void)
{
	// Read the T K data from outside file
	ifstream readin("KineticAndEnergyloss.txt", ios::in|ios::binary);
	if (!readin.is_open())
	{
		cout << "No KineticAndEnergyloss.txt in this directory! Put it in!" << endl;
		cout << "Data file is not found!" <<endl;
		system("pause");
		return false;
	}
	std::vector<std::vector<double>> columns;
	vector<double> Kinetic;
	vector<double> EnergyL;

	stringstream *stream(new stringstream);

	char c;
	bool comment(false);
	bool space(true);
	bool first(true);


	while (!readin.eof())
	{
		readin.get(c);
		switch (c)
		{
		case '\r':
		case '\n':
			if (!first)
			{
				unsigned long i(0);
				double value;

				while(!stream->eof())
				{
					(*stream) >> value;
					Kinetic.push_back(value);

					(*stream) >> value;
					EnergyL.push_back(value);
				}

				delete stream;
				stream = new stringstream;
			} 

			first   = true;
			comment = false;
			space   = true;
			break;
		case '#':
			comment = true;
			break;
		case '\t':
			c = ' ';
		case ' ':
			if (space)
			{
				break;
			}
		default:
			if (comment)
			{
				break;
			}

			if (c == ' ')
			{
				space = true;
			}
			else
			{
				if (space && (!first))
				{
					(*stream) << ' ';
				}
				first = false;
				(*stream) << c;
				space = false;
			}
		}
	}
	delete stream;
	vector<double>::size_type maxI(Kinetic.size());
	vector<double>::size_type maxJ(EnergyL.size());

	if (maxJ != maxI)
	{
		cout << "Data file has lines with a different number of columns." << endl;
		return false;
	}
	components.push_back(Kinetic);
	components.push_back(EnergyL);

	return true;
}

vector<vector<double>> LoadFileData::GetKineticAndEnergyLoss(void)
{
	return components;
}