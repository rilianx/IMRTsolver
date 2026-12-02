/*
 * Volume.h
 *
 *  Created on: 22 may. 2018
 *      Author: leslie
 */

#ifndef VOLUME_H_
#define VOLUME_H_

#include <map>
#include <list>
#include <string>

#include "../tools/Matrix.h"
#include "Collimator.h"

using namespace std;
using namespace maths;

namespace imrt {

  // Integers found in a string (e.g. the angles in a file name or in a line)
  list<int> get_angles(string str);

  /**
   * An organ (volume): number of voxels and dose deposition matrices for each angle
   * D[a](k,b): dose delivered to voxel k of the organ by the beamlet b of angle a
   */
  class Volume {
    public:
      Volume(const Collimator& collimator) : collimator(collimator), nb_voxels(0) { }

      // Read the deposition matrix of a file (the angles are read from the file name)
      void add_data(string depo_file);

      int getNbVoxels() const {return nb_voxels;}
      bool valid_angle(int angle) const { return (D.find(angle) != D.end()); }
      const Matrix& getDepositionMatrix(int angle) const { return D.at(angle); }

    private:
      const Collimator& collimator;
      map<int, Matrix> D;
      int nb_voxels;

      void set_data(string file, string file_map_voxels, list<int> angles);
  };
}

#endif /* VOLUME_H_ */
