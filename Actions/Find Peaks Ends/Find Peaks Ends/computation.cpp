#include "computation.h"

#include <math.h>
#include "DTDataFile.h"
#include "DTDoubleArrayOperators.h"
#include "DTUtilities.h"

struct criticalPair {
    double value;
    int index;
    
    bool operator<(const criticalPair &check) const {return value>check.value;}
};

returnGroup Computation(const DTTable &Table,int segments,int radius,
                        double arcSearchRadius,double separation,
                        double smoothing)
{
    if (segments<100) segments = 100;
    
    DTTableColumnPath2D pathColumn = Table("Path");
    DTTableColumnPoint2D centerColumn = Table("Center");
    DTTableColumnNumber mitoIDColumn = Table("mitoID");
    
    ssize_t howManyRows = Table.NumberOfRows();

    // For the max distance table
    ssize_t combinedLength = segments*howManyRows;
    ssize_t posInCombined = 0;
    DTMutableDoubleArray combined_mitoID(combinedLength);
    DTMutableDoubleArray combined_angles(combinedLength);
    DTMutableDoubleArray combined_valueByAngle(combinedLength);
    DTMutableDoubleArray combined_arcLengthByAngle(combinedLength);
    DTMutableDoubleArray combined_minValues(combinedLength);
    DTMutableDoubleArray combined_maxValues(combinedLength);

    // For the extrema table
    int lenOfExtrema = 10;
    int posInExtrema = 0;
    DTMutableDoubleArray extremaMitoID(lenOfExtrema);
    DTMutableDoubleArray extremaAngle(lenOfExtrema);
    DTMutableDoubleArray extremaArclength(lenOfExtrema);
    DTMutableDoubleArray extremaValue(lenOfExtrema);
    DTMutableDoubleArray extremaType(lenOfExtrema);
    DTMutableDoubleArray extremaPoint(2,lenOfExtrema);
    
    DTMutableList<criticalPair> localMaxima;
    
    DTMutableDoubleArray angles(segments);
    double dtheta = 2*M_PI/segments;
    for (int i=0;i<segments;i++) {
        angles(i) = i*dtheta;
    }
    DTMutableDoubleArray mitoIDList(segments);
    DTMutableDoubleArray valueByAngle(segments);
    DTMutableDoubleArray valueByAngleSmooth(segments);
    DTMutableDoubleArray arcLengthByAngle(segments);

    int radiusOfSmoothing = 0;
    int centerOfSmoothing = 0;
    DTMutableDoubleArray smoothingWeight;
    if (smoothing>0) {
        // The kernel scales like exp(-(angle^2)/(2*smoothing^2))
        // Threshold by something small, like 10^{-3}
        // exp(-(angle^2)/(2*smoothing^2)) = 0.001
        // -(angle^2)/(2*smoothing^2)) = log(0.001)
        // angle = sqrt((-log(0.001))*(2*smoothing^2))
        radiusOfSmoothing = round(sqrt((-log(0.001))*2)*smoothing/dtheta);
        if (radiusOfSmoothing>segments/2) radiusOfSmoothing = segments/2;
        centerOfSmoothing = radiusOfSmoothing;
        smoothingWeight = DTMutableDoubleArray(2*radiusOfSmoothing+1);
        smoothingWeight(radiusOfSmoothing) = 1;
        double radiusG = smoothing/dtheta;
        for (int off=1;off<=radiusOfSmoothing;off++) {
            smoothingWeight(centerOfSmoothing-off) = smoothingWeight(centerOfSmoothing+off) = exp(-(off*off)/(2*radiusG*radiusG));
        }
        // Normalize this vector
        double sum = 0;
        for (int i=0;i<smoothingWeight.Length();i++) {
            sum += smoothingWeight(i);
        }
        smoothingWeight /= sum;
    }

    for (ssize_t rowNumber=0;rowNumber<howManyRows;rowNumber++) {
        
        int posInExtremaAtStart = posInExtrema;
        
        DTDoubleArray loops = LoopForm(pathColumn(rowNumber)).Data();
        
        valueByAngle = 0.0;
        
        DTPoint2D center = centerColumn(rowNumber);
        
        int howMany = loops(1,0);
        int i,startAt,endAt;
        double totalArcLength = 0;
        double mitoID = mitoIDColumn(rowNumber);
        mitoIDList = mitoID;

        for (int segmentNumber=0;segmentNumber<howMany-1;segmentNumber++) {
            double x0 = loops(0,segmentNumber+1);
            double y0 = loops(1,segmentNumber+1);
            double x1 = loops(0,segmentNumber+2);
            double y1 = loops(1,segmentNumber+2);
            double lengthOfThisSegment = sqrt((x1-x0)*(x1-x0)+(y1-y0)*(y1-y0));
            
            double angle0 = atan2(y0-center.y,x0-center.x);
            double angle1 = atan2(y1-center.y,x1-center.x);
            if (angle0-angle1>1) {
                // Wrap around, add 2pi to angle1
                angle1 += 2*M_PI;
            }
            else if (angle0-angle1<-1) {
                angle0 += 2*M_PI;
            }
            
            double fraction0 = angle0/dtheta;
            double fraction1 = angle1/dtheta;
            
            if (angle0<angle1) {
                startAt = ceil(fraction0);
                endAt = floor(fraction1);
            }
            else {
                startAt = ceil(fraction1);
                endAt = floor(fraction0);
            }
            for (i=startAt;i<=endAt;i++) {
                // Compute the intersection of the ray
                double angle = i*dtheta;
                double c = cos(angle);
                double s = sin(angle);
                // t1*(c,s) and the line (x0-center.x,y0-center.y) + t2*(x1-x0,y1-y0)
                // t1*c = (x0-c.x) + t2*(x1-x0)
                // t1*s = (y0-c.y) + t2*(y1-y0)
                // Which is the linear system
                // [c   x0-x1][t1] --- x0-c.x
                // [s   y0-y1][t2] --- y0-c.y
                double det = c*(y0-y1) - s*(x0-x1);
                double inv11 = (y0-y1)/det;
                double inv12 = (x1-x0)/det;
                double inv22 = c/det;
                double inv21 = -s/det;
                double t1 = inv11*(x0-center.x) + inv12*(y0-center.y);
                double t2 = inv21*(x0-center.x) + inv22*(y0-center.y);
                // and the line (x0-c.x,y0-c.y) + t2*(x1-x0,y1-y0)
                int index = (i+segments)%segments; // Avoid negative indices
                if (t2<0) {
                    if (fabs(t2)<1e-11) {
                        t2 = 0.0;
                    }
                    else {
                        DTErrorMessage("");
                    }
                }
                if (t2>1) {
                    if (fabs(t2-1.0)<1e-11) {
                        t2 = 1.0;
                    }
                    else {
                        DTErrorMessage("");
                    }
                }
                if (t2<0 || t2>1) DTErrorMessage("");
                if (valueByAngle(index)<t1) {
                    valueByAngle(index) = t1;
                    // When t2=0 the arc length is at the start
                    // when t2=1 the arc length is at the end
                    arcLengthByAngle(index) = totalArcLength + t2*lengthOfThisSegment;
                }
            }
            // Positive rotation
            
            totalArcLength += lengthOfThisSegment;
        }
        
        if (smoothing>0) {
            // Need to smooth the valueByAngle, but do that in a periodic fashion
            for (int i=0;i<segments;i++) {
                double sum = 0;
                for (int j=-radiusOfSmoothing;j<=radiusOfSmoothing;j++) {
                    int index = (i+j+segments)%segments;
                    sum += valueByAngle(index)*smoothingWeight(centerOfSmoothing+j);
                }
                valueByAngleSmooth(i) = sum;
            }
            
            CopyValues(valueByAngle,valueByAngleSmooth);
        }
        
        // Now compute a windowed maxima/minima for the center portion
        DTMutableDoubleArray maxValues(segments);
        DTMutableDoubleArray minValues(segments);
        for (int i=0;i<segments;i++) {
            double minV = valueByAngle(i);
            double maxV = valueByAngle(i);
            for (int j = i-radius;j<=i+radius;j++) {
                double v = valueByAngle((segments+j)%segments);
                if (v<minV) minV = v;
                if (v>maxV) maxV = v;
            }
            maxValues(i) = maxV;
            minValues(i) = minV;
        }
        
        // Find local minima/maxima
        for (int i=0;i<segments;i++) {
            int testI = i+segments;
            if (valueByAngle((testI-1)%segments)<=valueByAngle(testI%segments) && valueByAngle(testI%segments)>valueByAngle((testI+1)%segments) && valueByAngle(i)==maxValues(i)) {
                if (posInExtrema==lenOfExtrema) {
                    extremaMitoID = IncreaseSize(extremaMitoID,lenOfExtrema);
                    extremaAngle = IncreaseSize(extremaAngle,lenOfExtrema);
                    extremaArclength = IncreaseSize(extremaArclength,lenOfExtrema);
                    extremaValue = IncreaseSize(extremaValue,lenOfExtrema);
                    extremaType = IncreaseSize(extremaType,lenOfExtrema);
                    extremaPoint = IncreaseSize(extremaPoint,2*lenOfExtrema);
                    lenOfExtrema = int(extremaAngle.Length());
                }
                extremaMitoID(posInExtrema) = mitoID;
                extremaAngle(posInExtrema) = angles(i);
                extremaArclength(posInExtrema) = arcLengthByAngle(i);
                extremaValue(posInExtrema) = valueByAngle(i);
                extremaType(posInExtrema) = 1;
                extremaPoint(0,posInExtrema) = center.x + cos(angles(i))*valueByAngle(i);
                extremaPoint(1,posInExtrema) = center.y + sin(angles(i))*valueByAngle(i);
                posInExtrema++;
            }
            
            if (valueByAngle((testI-1)%segments)>=valueByAngle(i) && valueByAngle(i)<valueByAngle((testI+1)%segments) && valueByAngle(i)==minValues(i)) {
                if (posInExtrema==lenOfExtrema) {
                    extremaMitoID = IncreaseSize(extremaMitoID,lenOfExtrema);
                    extremaAngle = IncreaseSize(extremaAngle,lenOfExtrema);
                    extremaArclength = IncreaseSize(extremaArclength,lenOfExtrema);
                    extremaValue = IncreaseSize(extremaValue,lenOfExtrema);
                    extremaType = IncreaseSize(extremaType,lenOfExtrema);
                    extremaPoint = IncreaseSize(extremaPoint,2*lenOfExtrema);
                    lenOfExtrema = int(extremaAngle.Length());
                }
                extremaMitoID(posInExtrema) = mitoID;
                extremaAngle(posInExtrema) = angles(i);
                extremaArclength(posInExtrema) = arcLengthByAngle(i);
                extremaValue(posInExtrema) = valueByAngle(i);
                extremaType(posInExtrema) = -1;
                extremaPoint(0,posInExtrema) = center.x + cos(angles(i))*valueByAngle(i);
                extremaPoint(1,posInExtrema) = center.y + sin(angles(i))*valueByAngle(i);
                posInExtrema++;
            }
        }
        
        // Modify what is type=-1 (minima) and type=1 (maxima)
        // The logic here is as follows:
        // - The largest maxima should be accepted, no matter what.
        // - Go through the maxima in decreasing order
        // - For a maxima, check
        //     - for an arc length window +/- arcSearchRadius
        //     - If there is a local minima within that distance, mark the maxima as type=2 (maxima, but of a different kind)
        
        
        if (posInExtrema-posInExtremaAtStart>localMaxima.Length()) {
            // Not big enough to contain the list
            localMaxima = IncreaseSize(localMaxima,localMaxima.Length()+(posInExtrema-posInExtremaAtStart));
        }
        int posInLocalMaxima = 0;
        for (int i=posInExtremaAtStart;i<posInExtrema;i++) {
            if (extremaType(i)==1) {
                localMaxima(posInLocalMaxima).index = i;
                localMaxima(posInLocalMaxima).value = extremaValue(i);
                posInLocalMaxima++;
            }
        }
        
        // bool arcIncreases = (valueByAngle(posInExtremaAtStart+1)>valueByAngle(posInExtremaAtStart+0));
        bool arcIncreases = (arcLengthByAngle(1)>arcLengthByAngle(0));
        int howManyInLoop = (posInExtrema-posInExtremaAtStart);
        
        std::sort(localMaxima.Pointer(),localMaxima.Pointer()+posInLocalMaxima);
        for (int i=posInLocalMaxima-1;i>0;i--) {
            int posOfMaxima = localMaxima(i).index; // Index in the accumulated list
            double valueOfExtrema = extremaValue(posOfMaxima);
            double arcLengthOfExtrema = extremaArclength(posOfMaxima);
            // angles go counter clockwise, see if the path does too.
            // go forward from posOfExtrema until I'm back to the beginning
            // or I've reached arcSearchRadius
            int pos = (posOfMaxima-posInExtremaAtStart+1)%howManyInLoop+posInExtremaAtStart;
            while (pos!=posInExtrema) {
                double thisArcLength = extremaArclength(pos);
                // Check if we wrapped around
                if (arcIncreases && thisArcLength<arcLengthOfExtrema) {
                    thisArcLength += totalArcLength;
                }
                else if (arcIncreases==false && thisArcLength>arcLengthOfExtrema) {
                    thisArcLength -= totalArcLength;
                }
                
                if (fabs(thisArcLength-arcLengthOfExtrema)>arcSearchRadius)
                    break; // No minima in this direction
                
                if (extremaType(pos)<0) {
                    // This is a minima, which means that we should ignore this maxima (too close to a min)
                    if (valueOfExtrema<extremaValue(pos)+separation) {
                        extremaType(posOfMaxima) = 2;
                        break;
                    }
                }
                else {
                    // this is a maxima. It is possible to get two maxima next to each other.
                    // Should exclude the smaller one, since there is no minima in between when this happens.
                    if (extremaValue(pos)>valueOfExtrema) {
                        extremaType(posOfMaxima) = 2;
                        break;
                    }
                }
                pos++;
            }
            
            if (extremaType(posOfMaxima)==1) {
                // Check the other direction.
                
                // pos = (posOfMaxima-posInExtremaAtStart+1)%howManyInLoop+posInExtremaAtStart;
                pos = (posOfMaxima-posInExtremaAtStart+howManyInLoop-1)%howManyInLoop+posInExtremaAtStart;
                while (pos!=posInExtrema) {
                    double thisArcLength = extremaArclength(pos);
                    // Check if we wrapped around
                    if (arcIncreases && thisArcLength>arcLengthOfExtrema) {
                        thisArcLength -= totalArcLength;
                    }
                    else if (arcIncreases==false && thisArcLength<arcLengthOfExtrema) {
                        thisArcLength += totalArcLength;
                    }
                    
                    if (fabs(thisArcLength-arcLengthOfExtrema)>arcSearchRadius)
                        break; // No minima in this direction
                    
                    if (extremaType(pos)<0) {
                        // This is a minima, which means that we should ignore this maxima (too close to a min)
                        if (valueOfExtrema<extremaValue(pos)+separation) {
                            extremaType(posOfMaxima) = 2;
                            break;
                        }
                    }
                    else {
                        // this is a maxima, should I exit?
                        // DTErrorMessage("Two maxima");
                    }
                    pos--;
                }
            }
            
        }
        
        MemoryCopy(combined_mitoID,posInCombined,mitoIDList);
        MemoryCopy(combined_angles,posInCombined,angles);
        MemoryCopy(combined_valueByAngle,posInCombined,valueByAngle);
        MemoryCopy(combined_arcLengthByAngle,posInCombined,arcLengthByAngle);
        MemoryCopy(combined_minValues,posInCombined,minValues);
        MemoryCopy(combined_maxValues,posInCombined,maxValues);
        posInCombined += segments;
    }
    
    returnGroup toReturn;
    toReturn.maxDistance = DTTable({
        CreateTableColumn("mitoID",combined_mitoID),
        CreateTableColumn("angle",combined_angles),
        CreateTableColumn("value",combined_valueByAngle),
        CreateTableColumn("arcLength",combined_arcLengthByAngle),
        CreateTableColumn("minValue",combined_minValues),
        CreateTableColumn("maxValue",combined_maxValues)
    });
    
    extremaMitoID = TruncateSize(extremaMitoID,posInExtrema);
    extremaAngle = TruncateSize(extremaAngle,posInExtrema);
    extremaArclength = TruncateSize(extremaArclength,posInExtrema);
    extremaValue = TruncateSize(extremaValue,posInExtrema);
    extremaType = TruncateSize(extremaType,posInExtrema);
    extremaPoint = TruncateSize(extremaPoint,2*posInExtrema);
    
    toReturn.extrema = DTTable({
        CreateTableColumn("mitoID",extremaMitoID),
        CreateTableColumn("angle",extremaAngle),
        CreateTableColumn("arcLength",extremaArclength),
        CreateTableColumn("value",extremaValue),
        CreateTableColumn("type",extremaType),
        CreateTableColumn("point",DTPointCollection2D(extremaPoint))
    });

    return toReturn;
}
