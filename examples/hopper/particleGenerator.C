// Written by sagar nayak on uqsnayak@uq.edu.au (qiz228059@iitd.ac.in)

#include <math.h>

#include <cassert>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
#include <random>
#include <algorithm>

#ifdef muParser 
#include "muParser.h"
#endif


// Set sphere related parameters.
static const double DIAMETER = 0.2;
static const int NDIM = 3;

int
main(int argc, char *argv[])
{
    const double DIAMETER = 1.0; 
    double RADIUS = 0.5 * DIAMETER;

    bool frontAndBackWalls = false;
    bool topAndBottomWalls = false;
    bool wallParticles = false;

    //generate y_com
    double x_com, y_com, z_com=0.5;

    std::ofstream strctFile("comFile.dat");
    double xstart = 15.0, xend = 45.0;
    double ystart = 35.0, yend = 55.0;

    y_com = ystart;
    while(y_com < yend+0.001)
    {
        x_com = xstart;
        while(x_com < xend+0.001)
        {
            strctFile << x_com << "\t" << y_com << "\t" << z_com << "\t" << RADIUS << "\t" << 0 << std::endl;
            x_com += 3.0 * RADIUS; 
        }
        y_com += 3.0 * RADIUS;
    }

    strctFile.close();
    
    
    return 0;
}
