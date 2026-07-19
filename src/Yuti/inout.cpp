/* file : gfg.c */
/* This is the c++ equivalent of two of the slowest python codes. Used to make the simulation run faster.
    Do not alter unless you are the developer. */


//swig -c++ -python inout.i
//python inout_setup.py build_ext --inplace

//export LD_LIBRARY_PATH=/opt/anaconda3/envs/tf_gpu/lib
//sudo mount -t cifs //10.61.43.78/Users/Guest_PSD/Documents/stashed/sh ushasi_mnt/ -o username=Guest_PSD,password=sac123,uid=sac,gid=sac


#include<iostream>
#include<vector>
#include<cstdlib>
#include<algorithm>
#include<array>
#include<cmath>


void printed(std::vector<double> yay) {
    for(uint i=0;i<yay.size();i++) std::cout<<yay[i]<<" ";
}

void printed(std::vector<int> yay) {
    for(uint i=0;i<yay.size();i++) std::cout<<yay[i]<<" ";
}

double max(std::vector<double> yay) {
    double m=yay[0];
    for(uint i=0;i<yay.size();i++) {
        if (yay[i]>m) m=yay[i];
    }
    return(m);
}

double min(std::vector<double> yay) {
    double m=yay[0];
    for(uint i=0;i<yay.size();i++) {
        if (yay[i]<m) m=yay[i];
    }
    return(m);
}

double sum(double* yay, int sz) {
    double sum=0;
    for(int i=0;i<sz;i++) {
        sum+=std::abs(yay[i]);
    }
    return(sum);
}

int sum(std::vector<int> yay) {
    int sum=0;
    for(uint i=0;i<yay.size();i++) {
        sum+=std::abs(yay[i]);
    }
    return(sum);
}

void minus(double diff[], double* a, double* b) {

    for(int i=0; i<3 ;i++) {
        diff[i] = a[i] - b[i];
    }

}

void minus(double diff[], std::array<double, 3> a, double* b) {

    for(int i=0; i<3 ;i++) {
        diff[i] = a[i] - b[i];
    }

}

std::vector<double> matmul_loop(std::vector<double> mat, std::vector<double> xarr,
    std::vector<double> yarr, std::vector<double> zarr) {
        std::vector<double> output;
        for(uint i =0; i<xarr.size(); i++) {
            // matrix multiplication
            for(uint r=0; r<9; r+=3) {
                double one = mat[r]*xarr[i] + mat[r+1]*yarr[i] + mat[r+2]*zarr[i];
                output.push_back(one);
            }
           
        }

        return(output);
}

void calc_centroid(double* centroid, std::vector<std::array<double, 3>> subarr) {
    // double centroid[3] = {0,0,0};

    for(uint c=0;c<subarr.size();c++) {
        centroid[0]+=subarr[c][0];
        centroid[1]+=subarr[c][1];
        centroid[2]+=subarr[c][2];
    }

    for(int i=0;i<3;i++) centroid[i] = centroid[i]/subarr.size();

}

std::vector<std::array<double, 3>> subshape_corners(double* corner, 
    double geom_edges[][2][3], int sze, int flag) {

        std::vector<std::array<double, 3>> subarr;
        // std::vector<int> subyes;

        for(int e = 0; e<sze; e++) {
            double edge_0[] = {0,0,0};
            double edge_1[] = {0,0,0};
            minus(edge_0, geom_edges[e][0], corner);
            minus(edge_1, geom_edges[e][1], corner);

            double v0 = sum(edge_0, 3) <  0.0001;
            double v1 = sum(edge_1, 3) <  0.0001;

            // if(v0) subyes.push_back(1);
            // else if (v1) subyes.push_back(-1);
            // else subyes.push_back(0)
            // if(flag==10 && v0==1 && v1==1) {
            //     std::cout<<sum(edge_0, 3)<<" "<<sum(edge_1, 3)<<std::endl;
            //     // std::cout<<" "<<geom_edges[e][1][0]<<" "<<geom_edges[e][1][1]<<" "<<geom_edges[e][1][2]<<std::endl;
            //     // std::cout<<" "<<geom_edges[e][0][0]<<" "<<geom_edges[e][0][1]<<" "<<geom_edges[e][0][2]<<std::endl;
            // }

            std::array<double, 3> arrv0 = {geom_edges[e][1][0], geom_edges[e][1][1], geom_edges[e][1][2]};
            std::array<double, 3> arrv1 = {geom_edges[e][0][0], geom_edges[e][0][1], geom_edges[e][0][2]};
            if(v0 && !v1) {subarr.push_back(arrv0);
                // std::cout<<"check excl:"<<v0<<" "<<arrv0[0]<<arrv0[1]<<arrv0[2]<<std::endl;
            }
            else if(v1 && !v0) {subarr.push_back(arrv1);
                // std::cout<<"check excl:"<<v1<<" "<<arrv1[0]<<arrv1[1]<<arrv1[2]<<std::endl;
            }
        }
        // int l = subarr.size() - 1;
        // std::cout<<subarr[l][0]<<subarr[l][1]<<subarr[l][2]<<std::endl<<std::endl;
        // printed(subarr[0])

        return(subarr);
}

std::vector<std::array<double, 3>> reorder_corners(std::vector<std::array<double, 3>> subarr, int flag) {

    // double centroid[3] = {0,0,0};

    // for(uint c=0;c<subarr.size();c++) {
    //     centroid[0]+=subarr[c][0];
    //     centroid[1]+=subarr[c][1];
    //     centroid[2]+=subarr[c][2];
    // }

    // for(int i=0;i<3;i++) centroid[i] = centroid[i]/subarr.size();

    double centroid[3] = {0,0,0};
    calc_centroid(centroid, subarr);

    // if(flag==10) std::cout<<subarr.size()<<std::endl;

    std::vector<double> angle;
    for(uint c=0;c<subarr.size();c++) {
        angle.push_back(atan2(subarr[c][1]-centroid[1], subarr[c][0]-centroid[0]));
    }

    // if(flag==10) std::cout<<angle.size()<<std::endl;

    std::vector<double> sortangle = {angle.begin(), angle.end()};
    std::sort(sortangle.begin(), sortangle.end());
    std::vector<int> sortind;

    // if(flag==10) std::cout<<sortangle.size()<<std::endl;
    std::vector<int> rangei;
    for(uint i=0;i<sortangle.size();i++) {rangei.push_back(i);}

    for(double ang : sortangle) {
        for (std::vector<int>::iterator it = rangei.begin(); it != rangei.end(); it++) {
            //check 
            // if(flag==10) std::cout<<ang<<" "<<angle[*it]<<std::endl;
            // if(flag==10) std::cout<<rangei.size()<<" ";
            if(angle[*it] == ang) {
                sortind.push_back(*it);
                rangei.erase(it);
                break;
                }
        }
    }

    // if(flag==10) std::cout<<sortind.size()<<std::endl;

    std::vector<std::array<double, 3>> newsubarr;
    for(int ind : sortind) newsubarr.push_back(subarr[ind]);

    // if(flag==10) std::cout<<newsubarr.size()<<std::endl;

    newsubarr.push_back(newsubarr[0]);

    return(newsubarr);
}

int refc_overlap_and_cgraze(double* corner, std::vector<std::array<double, 3>> subarr) {
    
    bool refc_overlap = 0;

    for(uint c=0;c<subarr.size();c++) {
        double diff[] = {0,0,0};
        std::array<double, 3> checkcorn = subarr[c];
        minus(diff, checkcorn, corner);

        bool sm = sum(diff, 2)< 0.00001;
        if(sm) {
            refc_overlap=1;
            break;
        }
    }

    if(refc_overlap) return(1);
    bool corn_graze = 0;

    for(uint c=0;c<subarr.size();c++) {
        
        double diff = std::abs(subarr[c][1] - corner[1]);
        if(diff<0.00001) {corn_graze = 1; break;}
    }

    if(corn_graze) return(2);
    else return(0);
}

std::vector<std::array<double, 2>> reorder_boundary_pt(std::vector<std::array<double, 2>> boundarypt) {
    // unique boundary pts
    std::vector<std::array<double, 2>> unique_pt;
    for(uint i=0;i<boundarypt.size();i++) {
        bool equal_flag = 0;
        for(uint j=0;j<unique_pt.size();j++){
            if(std::abs(boundarypt[i][0]-unique_pt[j][0]) < 0.00001 
                && std::abs(boundarypt[i][1]-unique_pt[j][1]) < 0.00001) {
                    equal_flag=1;
                    break;
                }
        }
        if(!equal_flag) unique_pt.push_back(boundarypt[i]);
    }
    
    
    double centroid[2] = {0,0};

    for(uint c=0;c<unique_pt.size();c++) {
        centroid[0]+=unique_pt[c][0];
        centroid[1]+=unique_pt[c][1];
    }

    for(int i=0;i<2;i++) centroid[i] = centroid[i]/unique_pt.size();

    std::vector<double> angle;
    for(uint c=0;c<unique_pt.size();c++) {
        angle.push_back(atan2(unique_pt[c][1]-centroid[1], unique_pt[c][0]-centroid[0]));
    }

    std::vector<double> sortangle = {angle.begin(), angle.end()};
    std::sort(sortangle.begin(), sortangle.end());
    std::vector<int> sortind;

    for(double ang : sortangle) {
        for(uint i=0;i<sortangle.size();i++) {
            if(angle[i] == ang) sortind.push_back(i);
        }
    }

    std::vector<std::array<double, 2>> newboundary;
    for(int ind : sortind) newboundary.push_back(unique_pt[ind]);

    return(newboundary);



}

std::vector<double> calculate_projection(std::vector<double> gmc_x, std::vector<double> gmc_y,std::vector<double> gmc_z,
    std::vector<double> gme1_x,std::vector<double> gme1_y,std::vector<double> gme1_z,
    std::vector<double> gme2_x,std::vector<double> gme2_y,std::vector<double> gme2_z) {

        // generate the 3d, 2d arrays
        int szc = gmc_x.size();
        double geom_corner[szc][3];
        
        for(int i = 0; i<szc; i++) {
            geom_corner[i][0] = gmc_x[i];
            geom_corner[i][1] = gmc_y[i];
            geom_corner[i][2] = gmc_z[i];
        }

        int sze = gme1_x.size();
        double geom_edges[sze][2][3];
        
        for(int i = 0; i<sze; i++) {
            geom_edges[i][0][0] = gme1_x[i];
            geom_edges[i][0][1] = gme1_y[i];
            geom_edges[i][0][2] = gme1_z[i];
            geom_edges[i][1][0] = gme2_x[i];
            geom_edges[i][1][1] = gme2_y[i];
            geom_edges[i][1][2] = gme2_z[i];
        }

        std::vector<std::array<double, 2>> boundary_pt;

        for(int c=0;c<szc;c++) {
            // std::vector<double> tcorner(geom_corner[c][0], geom_corner[c][0]);
           
            // sub shape corners
            std::vector<std::array<double, 3>> subarr = subshape_corners(geom_corner[c], geom_edges, sze, c);

            

            // reorder subarr and reappend the corner
            double centroid[3] ={0,0,0};
            calc_centroid(centroid, subarr);
            subarr= reorder_corners(subarr, c);

            // std::cout<<"corner choice cpp: "<<c<<" "<<subarr.size()<<std::endl;
            // for(uint i = 0; i<subarr.size(); i++) {
            //     std::cout<<subarr[i][0]<<" "<<subarr[i][1]<<" "<<subarr[i][2]<<std::endl;
            // }

            // check if 2d point belongs to 2d shape
            double tcorner[3];
            std::copy_n(geom_corner[c], 3, tcorner);
            
            int prob_corner = refc_overlap_and_cgraze(geom_corner[c], subarr);
            if(prob_corner==1) {
                boundary_pt.push_back(std::array<double, 2> {geom_corner[c][0], geom_corner[c][1]});
                // std::cout<<"rogue corner"<<std::endl;
                continue;
            }

            // corner graze
            if(prob_corner==2) {
                tcorner[1] = geom_corner[c][1] - copysign(1, geom_corner[c][1] - centroid[1])*0.001 + 0.00001;
                
            }

            // std::cout<<"into ray trace cpp: "<<c<<" "<<geom_corner[c][0]<<" "<<geom_corner[c][1]<<" "<<geom_corner[c][2]<<std::endl;
            // std::cout<<"into ray trace cpp: "<<c<<std::endl;

            // ray tracing
            std::vector<int> counts;
            for(uint i=0;i<subarr.size()-1; i++) {
                if(std::abs(subarr[i+1][1]-subarr[i][1])<0.00001) counts.push_back(0);
                else if((tcorner[1]>std::max(subarr[i+1][1], subarr[i][1])+0.00001) ||
                    (tcorner[1]<std::min(subarr[i+1][1], subarr[i][1])-0.00001)) counts.push_back(0);
                else {
                    double x = (tcorner[1] - subarr[i][1])*(subarr[i+1][0]-subarr[i][0])/(subarr[i+1][1]-subarr[i][1]) + subarr[i][0];
                    
                    if(tcorner[0]<x-0.000001) counts.push_back(1);
                    else counts.push_back(0);
                }
            }
            
            int val = sum(counts);
            // std::cout<<c<<" "<<val<<std::endl;
            if(val%2 == 0) {
            boundary_pt.push_back(std::array<double, 2> {geom_corner[c][0], geom_corner[c][1]});}



            // for(uint i = 0; i<subarr.size(); i++) {
            //     std::cout<<subarr[i][0]<<" "<<subarr[i][1]<<" "<<subarr[i][2]<<std::endl;
            // }
           
            
        }
        
        // std::cout<<"boundary:"<<boundary_pt.size()<<std::endl;
        // for(uint i = 0; i<boundary_pt.size(); i++) {
        //         std::cout<<boundary_pt[i][0]<<" "<<boundary_pt[i][1]<<std::endl;
        //     }

        //reorder boundary now
        boundary_pt = reorder_boundary_pt(boundary_pt);

        

        std::vector<double> bp_flat;
        for(std::array<double, 2> el : boundary_pt) {
            bp_flat.push_back(el[0]);
            bp_flat.push_back(el[1]);
        }

        return(bp_flat);

}



std::vector<int> in_or_out(std::vector<double> refx,std::vector<double> refy, std::vector<double> newshx , std::vector<double> newshy) {
    
    
    int n=newshx.size();
    double minshx=min(newshx);
    double maxshx=max(newshx);
    double minshy=min(newshy);
    double maxshy=max(newshy);

    std::vector<int> distarr;

    for(uint j=0;j<refx.size(); j++) {
        // eliminate stuff outside bounding box
        if(refx[j]<minshx || refx[j]>maxshx || refy[j]>maxshy || refy[j]<minshy) {
            distarr.push_back(0);
        }

        else {
            newshx.push_back(newshx[0]);
            newshy.push_back(newshy[0]);

            // ray tracing horizontal
            std::vector<double> intsecty;

            for(int i=0; i<n; i++) {
                // outside y range
                if( (refy[j]<std::min(newshy[i], newshy[i+1])) || (refy[j]> std::max(newshy[i], newshy[i+1]))) {
                    intsecty.push_back(0);}
                // horizontal edge
                else if(newshy[i+1]-newshy[i]<0.00001 && newshy[i+1]-newshy[i]>-0.00001) {
                    intsecty.push_back(0);}
                else { 
                    double x = (refy[j] - newshy[i])*(newshx[i+1]-newshx[i])/(newshy[i+1]-newshy[i]) + newshx[i];
                    
                    if(refx[j]<x) {intsecty.push_back(1); } //intersect
                    else {intsecty.push_back(0); }  // other side of line

                }
            } 

            int sum = 0;
            for(uint i=0; i<intsecty.size();i++) {sum+=intsecty[i]; }

            if(sum%2 !=0) distarr.push_back(1);
            else distarr.push_back(0); 

        }

    }

    
    return(distarr);

}

// calculate blocker array for megastructures, its a double nested loop, so putting it in cpp. one blocker array for each
// star in star mask
std::vector<int> blocker_set(std::vector<int> star_mask, std::vector<double> maxx_arr, std::vector<double> maxy_arr, std::vector<double> maxz_arr,
    std::vector<double> minx_arr, std::vector<double> miny_arr, std::vector<double> minz_arr) {

        std::vector<int> block_arr;

        for(uint i=0;i<star_mask.size(); i++) {
            if(star_mask[i]==0) continue;
            else {
                for(uint j=0;j<star_mask.size(); j++) {
                    if(i == j) block_arr.push_back(0);
                    else {
                        int t1 = (minz_arr[j] > maxz_arr[i]);
                        int t2 = (minx_arr[j] < maxx_arr[i]) && (maxx_arr[j] > minx_arr[i]);
                        int t3 = (miny_arr[j] < maxy_arr[i]) && (maxy_arr[j] > miny_arr[i]);

                        bool val = t1 && t2 && t3;
                        block_arr.push_back(val);
                    }
                }
            }
        }
        
        return(block_arr);        

}


int main() {
    
    // printed(val);

    return(0);
}
