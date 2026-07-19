/* This is an interface file generated for swig. Utilized to create a python wrapper for c++. Do not
    alter unless you are a developer. */



%module inout
%{
  #include "inout.h"
  
%}

%include "std_vector.i"
%include "std_array.i"
// %include "std_cstdlib.i"
// Instantiate templates used by example
namespace std {
   %template(IntVector) vector<int>;
   %template(DoubleVector) vector<double>;
  //  %template(DoubleMatrix) vector<array<double, 2>>;
}

// Include the header file with above prototypes
%include "inout.h"
std::vector<int> in_or_out(std::vector<double> refx,std::vector<double> refy, std::vector<double> newshx , std::vector<double> newshy) ;

std::vector<double> calculate_projection(std::vector<double> gmc_x, std::vector<double> gmc_y,std::vector<double> gmc_z,
    std::vector<double> gme1_x,std::vector<double> gme1_y,std::vector<double> gme1_z,
    std::vector<double> gme2_x,std::vector<double> gme2_y,std::vector<double> gme2_z);

std::vector<double> matmul_loop(std::vector<double> mat, std::vector<double> xarr,
    std::vector<double> yarr, std::vector<double> zarr);

std::vector<int> blocker_set(std::vector<int> star_mask, std::vector<double> maxx_arr, std::vector<double> maxy_arr, std::vector<double> maxz_arr,
    std::vector<double> minx_arr, std::vector<double> miny_arr,  std::vector<double> minz_arr);

// std::vector<std::array<double, 3>> subshape_corners(double* corner, 
//     double geom_edges[][2][3], int sze);
// std::vector<double> bpx;
// std::vector<double> bpy;