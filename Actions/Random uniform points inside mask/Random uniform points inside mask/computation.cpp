#include "computation.h"

#include <math.h>
#include "DTDataFile.h"
#include "DTDoubleArrayOperators.h"
#include "DTMask2D.h"
#include "DTTable.h"
#include "DTUtilities.h"
#include "DTRandom.h"

DTTable Realization(const DTMesh2DGrid &grid,
                    const DTCharArray &mask,
                    DTRandom &randNumber,
                    int length)
{
    DTMutableDoubleArray timeList(length);
    DTMutableDoubleArray pointList(2,length);
    
    //DTMesh2DGrid grid = region.Grid();
    //DTCharArray mask = region.Mask().MaskArray();
    ssize_t m = grid.m();
    // ssize_t mn = m*n;
    double width = grid.m();
    double height = grid.n();
    double h = grid.dx();
    DTPoint2D origin = grid.Origin();
    double x0 = origin.x;
    double y0 = origin.y;

    // Assume that most of the entries are included
    // If that is not the case I can create a list of all of the interior points
    // and then draw a offset into that list at random
    
    ssize_t i,j,ij;
    double x,y;
    for (ssize_t pos=0;pos<length;pos++) {
        // Random in space
        while (1) {
            x = randNumber.UniformHalf()*width;
            y = randNumber.UniformHalf()*height;
            i = floor(x);
            j = floor(y);
            ij = i+j*m;
            if (mask(ij)) {
                pointList(0,pos) = x0 + x*h; // (i-0.5)*h;
                pointList(1,pos) = y0 + y*h; // (j-0.5)*h;
                break;
            }
        }
    }

    return DTTable({
        CreateTableColumn("point",DTPointCollection2D(pointList))
    });
}
DTTable Computation(const DTMask2D &mask,double count,int seed)
{
    // DTCharArray onoff = mask.MaskArray(); // array of 0 and 1 (included)

    DTMesh2DGrid grid = mask.Grid();
    DTCharArray maskArray = mask.MaskArray();
    DTRandom randNumbers(seed);
    
    return  Realization(grid,
                        maskArray,
                        randNumbers,
                        count);
}
