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
#include <vector>
#include <string>

#include "Collimator.h"

using namespace std;

namespace imrt {

  // Integers found in a string (e.g. the angles in a file name or in a line)
  list<int> get_angles(string str);

  // Sparse deposition matrix of an angle, by column:
  // columns[b] = (k, dose deposited in voxel k by beamlet b), non-zero doses sorted by k
  typedef vector< vector< pair<int,double> > > SparseDeposition;

  /**
   * An organ (volume): number of voxels and dose deposition of each beamlet of each angle.
   */
  class Volume {
    public:
      Volume(const Collimator& collimator) : collimator(collimator), nb_voxels(0) { }

      /* Read a deposition file (the angles are read from the file name).
       * A binary cache (depo_file.bin) is created the first time and used afterwards. */
      void add_data(string depo_file);

      int getNbVoxels() const {return nb_voxels;}
      bool valid_angle(int angle) const { return (D.find(angle) != D.end()); }
      const SparseDeposition& getDeposition(int angle) const { return D.at(angle); }

    private:
      const Collimator& collimator;
      map<int, SparseDeposition> D;
      int nb_voxels;

      void read_text(string file, string file_map_voxels, const list<int>& angles);
      bool read_cache(const string& cache_file, const string& source_file, const list<int>& angles);
      void write_cache(const string& cache_file, const string& source_file, const list<int>& angles) const;
  };
}

#endif /* VOLUME_H_ */
