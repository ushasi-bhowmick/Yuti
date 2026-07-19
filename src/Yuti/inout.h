/* This is the corresponding header file for the c++ code. Do not alter unless you are the developer. */

#include<vector>
#include<cstdlib> 
#include<algorithm>
#include<array>
#include<cmath>

// std::vector<double> bpx;
// std::vector<double> bpy;

std::vector<int> in_or_out(std::vector<double> refx,std::vector<double> refy, std::vector<double> newshx , std::vector<double> newshy) ;

std::vector<double> calculate_projection(std::vector<double> gmc_x, std::vector<double> gmc_y,std::vector<double> gmc_z,
    std::vector<double> gme1_x,std::vector<double> gme1_y,std::vector<double> gme1_z,
    std::vector<double> gme2_x,std::vector<double> gme2_y,std::vector<double> gme2_z);

double max(std::vector<double> yay);
double min(std::vector<double> yay);
double sum(double* yay, int sz);
int sum(std::vector<int> yay);
void minus(double diff[], double* a, double* b);
void minus(double diff[], std::array<double, 3> a, double* b);
void calc_centroid(double* centroid, std::vector<std::array<double, 3>> subarr);

std::vector<std::array<double, 3>> subshape_corners(double* corner, 
    double geom_edges[][2][3], int sze, int flag);

std::vector<std::array<double, 3>> reorder_corners(std::vector<std::array<double, 3>> subarr, int flag);

int refc_overlap_and_cgraze(double* corner, std::vector<std::array<double, 3>> subarr);

std::vector<std::array<double, 2>> reorder_boundary_pt(std::vector<std::array<double, 2>> boundarypt);

std::vector<double> matmul_loop(std::vector<double> mat, std::vector<double> xarr,
    std::vector<double> yarr, std::vector<double> zarr);

std::vector<int> blocker_set(std::vector<int> star_mask, std::vector<double> maxx_arr, std::vector<double> maxy_arr, std::vector<double> maxz_arr,
    std::vector<double> minx_arr, std::vector<double> miny_arr, std::vector<double> minz_arr);
