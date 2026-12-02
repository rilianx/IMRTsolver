#ifndef __MATRIX_H__
#define __MATRIX_H__

#include <vector>

namespace maths {

/* Dense row-major matrix of doubles */
class Matrix {
public:
    Matrix() : rows_(0), cols_(0) { }
    Matrix(int rows, int cols) : rows_(rows), cols_(cols), p(rows*cols, 0.0) { }

    int nb_rows() const {return rows_;}
    int nb_cols() const {return cols_;}

    inline double& operator()(int x, int y) { return p[x*cols_+y]; }
    inline double operator()(int x, int y) const { return p[x*cols_+y]; }

private:
    int rows_, cols_;
    std::vector<double> p;
};

}

#endif
