/*
 * FluenceMap.cpp
 *
 *  Created on: 1 june 2021
 *      Author: iaraya
 */

#include "Evaluator.h"

namespace imrt {

FluenceMap::FluenceMap(vector<Volume>& volumes, const Collimator& collimator) :
	volumes(volumes), nb_organs(volumes.size()), nb_voxels(volumes.size()),
	deltaFM(volumes.size()), acc(volumes.size()), touched(volumes.size()) {

	for(int o=0; o<nb_organs; o++){
		nb_voxels[o]=volumes[o].getNbVoxels();
		FM.push_back(vector<double>(nb_voxels[o], 0.0));
		acc[o].assign(nb_voxels[o], 0.0);
		touched[o].assign(nb_voxels[o], 0);
	}

	// sparse (column-wise) copy of the deposition matrices
	for (int i=0; i<collimator.getNbAngles(); i++){
		int angle = collimator.getAngle(i);
		auto& cols = beamlet2voxels[angle];
		cols.resize(nb_organs);
		for(int o=0; o<nb_organs; o++){
			if(!volumes[o].valid_angle(angle)) continue;
			const Matrix& D = volumes[o].getDepositionMatrix(angle);
			int nb_beamlets = collimator.getNangleBeamlets(angle);
			cols[o].resize(nb_beamlets);
			for(int k=0; k<nb_voxels[o]; k++)
				for(int b=0; b<min(nb_beamlets, D.nb_cols()); b++)
					if(D(k,b) != 0.0) cols[o][b].push_back(make_pair(k, D(k,b)));
		}
	}
}

// Generate the dose distribution of each organ from scratch
void FluenceMap::computeFM(const Plan& p){
	for(int o=0; o<nb_organs; o++)
		std::fill(FM[o].begin(), FM[o].end(), 0.0);

	for(auto s: p.get_stations()){
		int angle = s->getAngle();
		auto& cols = beamlet2voxels.at(angle);
		for(int o=0; o<nb_organs; o++){
			for(int b=0; b<cols[o].size(); b++){
				double intensity = s->getIntensity(b);
				for(auto& kd : cols[o][b])
					if(kd.second > 0.0) FM[o][kd.first] += kd.second*intensity;
			}
		}
	}
}

// Get the changes in the dose distribution related to the list of changes
// (beamlet, delta intensity) of the station with the given angle
const DeltaFM& FluenceMap::compute_deltaFM(const list< pair< int, double > >& changes, double angle) const{
	auto& cols = beamlet2voxels.at(angle);
	for(int o=0; o<nb_organs; o++){
		vector< pair<int,double> >& d = deltaFM[o];
		d.clear();
		if(cols[o].empty()) continue;

		// a single beamlet: its column is already sorted by voxel
		if(changes.size()==1){
			double delta_intensity = changes.front().second;
			for(auto& kd : cols[o][changes.front().first]){
				double delta = kd.second*delta_intensity;
				if(delta != 0.0) d.push_back(make_pair(kd.first, delta));
			}
			continue;
		}

		// several beamlets: accumulate the changes of each voxel (in the order of the changes)
		vector<int>& keys = keys_ws;
		keys.clear();
		for (auto& let : changes){
			for(auto& kd : cols[o][let.first]){
				int k = kd.first;
				if(!touched[o][k]) { touched[o][k]=1; keys.push_back(k); }
				acc[o][k] += kd.second*let.second;
			}
		}

		// collect the voxels in increasing order
		if(keys.size() > nb_voxels[o]/16){
			for(int k=0; k<nb_voxels[o]; k++){
				if(!touched[o][k]) continue;
				if(acc[o][k] != 0.0) d.push_back(make_pair(k, acc[o][k]));
				acc[o][k] = 0.0; touched[o][k] = 0;
			}
		}else{
			std::sort(keys.begin(), keys.end());
			for(int k : keys){
				if(acc[o][k] != 0.0) d.push_back(make_pair(k, acc[o][k]));
				acc[o][k] = 0.0; touched[o][k] = 0;
			}
		}
	}
	return deltaFM;
}

void FluenceMap::updateFM(const DeltaFM& deltaFM){
	for(int o=0; o<deltaFM.size(); o++)
		for(auto& kk : deltaFM[o])
			FM[o][kk.first] += kk.second;
}

}
