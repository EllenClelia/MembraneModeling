#include "computation.h"

#include <math.h>
#include "DTDoubleArrayOperators.h"
#include "DTUtilities.h"
#include "DTRandom.h"
#include "DTImage.h"

MyGroup Computation(const DTTable &initial,int boundary,double D,double dt,
                    const DTMask2D &mask,int seed,const DTImage &distance)
{
    // boundary==0 - reflect
    // boundary==1 - try again
    // boundary==2 - stop the trajectory
    DTTableColumnPoint2D pointsColumn = initial("startPt");
    DTDoubleArray startPoint = pointsColumn.Points().Data();

    DTTableColumnNumber numberColumn = initial("track");
    DTDoubleArray trackIDList = numberColumn.DoubleVersion();
    ssize_t howManyTracks = trackIDList.Length();

    numberColumn = initial("startTime");
    DTDoubleArray startTime = numberColumn.DoubleVersion();
    
    numberColumn = initial("endTime");
    DTDoubleArray endTime = numberColumn.DoubleVersion();

    DTCharArray maskArray = mask.MaskArray();
    
    DTImageChannel channel = distance(0);
    channel = ConvertToDouble(channel);
    DTDoubleArray distanceValues = channel.DoubleArray();
    
    DTMesh2DGrid grid = mask.Grid();
    double x0 = grid.Origin().x;
    double y0 = grid.Origin().y;
    double h = grid.dx();
    ssize_t maxI = mask.m()-1;
    ssize_t maxJ = mask.n()-1;

    // point_T1
    //   DTTableColumnPoint2D pointsColumn = initial("point_T1");
    //   DTPointCollection2D point_T1 = pointsColumn.Points();
    // TRACK_ID
    
    ssize_t lengthOfPointList = trackIDList.Length()*10; // Ballpark
    ssize_t posInOutput = 0;
    DTMutableDoubleArray outputPoints(2,lengthOfPointList);
    DTMutableDoubleArray outputTrackID(lengthOfPointList);
    DTMutableDoubleArray outputTimeValues(lengthOfPointList);

    ssize_t lengthOfBounceList = 500;
    ssize_t posInBounce = 0;
    DTMutableDoubleArray bouncePoints(2,lengthOfBounceList);
    DTMutableDoubleArray bounceTrackID(lengthOfBounceList);
    DTMutableDoubleArray bounceTimeValues(lengthOfBounceList);
    DTMutableDoubleArray bounceDistance(lengthOfBounceList);
    
    ssize_t lengthOfStepsList = 500;
    ssize_t posInSteps = 0;
    DTMutableDoubleArray stepsTimeValues(lengthOfStepsList);
    DTMutableDoubleArray stepsStartPoint(2,lengthOfStepsList);
    DTMutableDoubleArray stepsEndPoint(2,lengthOfStepsList);
    DTMutableDoubleArray stepsDx(lengthOfStepsList);
    DTMutableDoubleArray stepsDy(lengthOfStepsList);
    DTMutableDoubleArray stepsTrack(lengthOfStepsList);
    
    DTRandom randGen(seed);
    DTMutableDoubleArray randNumbers(2,300);
    int timeV;
    double scale = 1*sqrt(2*D*dt)/h; // in terms of h mask.Grid().dx();

    for (ssize_t trackNumber=0;trackNumber<howManyTracks;trackNumber++) {
        int startAt = startTime(trackNumber);
        int endAt = endTime(trackNumber)+1;
        double trackID = trackIDList(trackNumber);
        if (randNumbers.n()<endAt-startAt) {
            randNumbers = IncreaseSize(randNumbers,randNumbers.Length()+(endAt-startAt)*2);
        }
        randGen.Normal(randNumbers.Pointer(),(endAt-startAt)*2);
        
        double xPoint = startPoint(0,trackNumber);
        double yPoint = startPoint(1,trackNumber);
        
        double xPixel = (xPoint-x0)/h;
        double yPixel = (yPoint-y0)/h;
        if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || // Outside the array
            distanceValues(round(xPixel),round(yPixel))>0) { // distance needs to be negative to be inside
            // Outside the domain. Need to tweak the pixel a little bit to get into the domain
            int i = round(xPixel);
            int j = round(yPixel);
            double closestValue = -10;
            double closestI = round(xPixel);
            double closestJ = round(yPixel);
            if (j<maxJ && distanceValues(i,j+1)<0 && distanceValues(i,j+1)>closestValue) { // Up
                closestI = i;
                closestJ = j+1;
                closestValue = distanceValues(i,j+1);
            }
            if (i<maxI && distanceValues(i+1,j)<0 && distanceValues(i+1,j)>closestValue) { // Right
                closestI = i+1;
                closestJ = j;
                closestValue = distanceValues(i+1,j);
            }
            if (i>0 && distanceValues(i-1,j)<0 && distanceValues(i-1,j)>closestValue) { // Left
                closestI = i-1;
                closestJ = j;
                closestValue = distanceValues(i-1,j);
            }
            if (j>0 && distanceValues(i,j-1)<0 && distanceValues(i,j-1)>closestValue) { // Down
                closestI = i;
                closestJ = j-1;
                closestValue = distanceValues(i,j-1);
            }
            if (closestValue==-10) {
                // Search the diagonal
                if (j<maxJ && i<maxI && distanceValues(i+1,j+1)<0 && distanceValues(i+1,j+1)>closestValue) { // +(1,1)
                    closestI = i+1;
                    closestJ = j+1;
                    closestValue = distanceValues(i+1,j+1);
                }
                if (j<maxJ && i>0 && distanceValues(i-1,j+1)<0 && distanceValues(i-1,j+1)>closestValue) { // +(-1,1)
                    closestI = i-1;
                    closestJ = j+1;
                    closestValue = distanceValues(i-1,j+1);
                }
                if (j>0 && i<maxI && distanceValues(i+1,j-1)<0 && distanceValues(i+1,j-1)>closestValue) { // +(1,-1)
                    closestI = i+1;
                    closestJ = j-1;
                    closestValue = distanceValues(i+1,j-1);
                }
                if (j>0 && i>0 && distanceValues(i-1,j-1)<0 && distanceValues(i-1,j-1)>closestValue) { // +(-1,-1)
                    closestI = i-1;
                    closestJ = j-1;
                    closestValue = distanceValues(i-1,j-1);
                }
            }
            if (closestValue==-10) {
                // Go a little further, but just in the x and y direction (not all 25-9 points)
                if (j+1<maxJ && distanceValues(i,j+2)<0 && distanceValues(i,j+2)>closestValue) { // Up
                    closestI = i;
                    closestJ = j+2;
                    closestValue = distanceValues(i,j+2);
                }
                if (i+1<maxI && distanceValues(i+2,j)<0 && distanceValues(i+2,j)>closestValue) { // Right
                    closestI = i+2;
                    closestJ = j;
                    closestValue = distanceValues(i+2,j);
                }
                if (i>1 && distanceValues(i-2,j)<0 && distanceValues(i-2,j)>closestValue) { // Left
                    closestI = i-2;
                    closestJ = j;
                    closestValue = distanceValues(i-2,j);
                }
                if (j-1>0 && distanceValues(i,j-2)<0 && distanceValues(i,j-2)>closestValue) { // Down
                    closestI = i;
                    closestJ = j-2;
                    closestValue = distanceValues(i,j-2);
                }
            }
            if (closestValue==-10) {
                DTErrorMessage("Still having issues moving away from the boundary");
                continue;
            }
            xPixel = closestI;
            yPixel = closestJ;
            xPoint = x0+xPixel*h;
            yPoint = y0+yPixel*h;
            // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");
        }
        // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");


        if (posInOutput+(endAt-startAt)+2>outputTrackID.Length()) {
            ssize_t increaseBy = posInOutput+(endAt-startAt)+2;
            outputPoints = IncreaseSize(outputPoints,2*increaseBy);
            outputTrackID = IncreaseSize(outputTrackID,increaseBy);
            outputTimeValues = IncreaseSize(outputTimeValues,increaseBy);
            lengthOfPointList = outputTimeValues.Length();
        }
        
        outputPoints(0,posInOutput) = xPoint;
        outputPoints(1,posInOutput) = yPoint;
        outputTrackID(posInOutput) = trackID;
        outputTimeValues(posInOutput) = startAt;
        posInOutput++;

        int posInRandom = 0;
        bool stopTrack = false;
        for (timeV=startAt;timeV<endAt;timeV++) {
            
            double xPixelStart = xPixel;
            double yPixelStart = yPixel;
            
            // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");
            
            double stepX = scale*randNumbers(0,posInRandom);
            double stepY = scale*randNumbers(1,posInRandom);
            posInRandom++;
            double length = sqrt(stepX*stepX+stepY*stepY); // Length of step in pixels.
            
            // Find how far away from the the boundary this pixel is
            double distFromBoundary = distanceValues(round(xPixel),round(yPixel))/h;
            if (distFromBoundary+length<-1 &&
                xPixel+stepX>=0 && yPixel+stepY>=0 &&
                xPixel+stepX<=maxI && yPixel+stepY<=maxJ) {
                // Safe to take this step, will not cross the boundary
                xPixel += stepX;
                yPixel += stepY;
                
                // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");
            }
            else {
                if (boundary==0) {
                    // This will cross, or get very close to the boundary. Need to step carefully
                    if (posInBounce+100>lengthOfBounceList) {
                        bounceTimeValues = IncreaseSize(bounceTimeValues);
                        bounceDistance = IncreaseSize(bounceDistance);
                        bouncePoints = IncreaseSize(bouncePoints);
                        bounceTrackID = IncreaseSize(bounceTrackID);
                        lengthOfBounceList = bounceTimeValues.Length();
                    }
                    double needToTravel = length;
                    
                    // Starting point
                    bounceTimeValues(posInBounce) = timeV;
                    bounceDistance(posInBounce) = needToTravel;
                    bouncePoints(0,posInBounce) = xPixel*h+x0;
                    bouncePoints(1,posInBounce) = yPixel*h+y0;
                    bounceTrackID(posInBounce) = trackID;
                    posInBounce++;
                    // Direction in terms of pixels
                    double dirX = stepX/length;
                    double dirY = stepY/length;
                    // Now march in this direction until I leave the mask or
                    // reach the travel distance, whichever happens first
                    double step = 1.0;
                    while (needToTravel>0) {
                        if (step>needToTravel) step = needToTravel;
                        double checkX = xPixel+dirX*step;
                        double checkY = yPixel+dirY*step;
                        if (checkX>=0 && checkY>=0 && checkX<=maxI && checkY<=maxJ && distanceValues(round(checkX),round(checkY))<0) {
                            // This point is still inside the domain
                            xPixel = checkX;
                            yPixel = checkY;
                            // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");
                            needToTravel -= step;
                            bounceTimeValues(posInBounce) = timeV;
                            bounceDistance(posInBounce) = needToTravel;
                            bouncePoints(0,posInBounce) = xPixel*h+x0;
                            bouncePoints(1,posInBounce) = yPixel*h+y0;
                            bounceTrackID(posInBounce) = trackID;
                            posInBounce++;
                        }
                        else {
                            // Hit the boundary, can't take this step. Need to change the direction
                            double angle = randGen.UniformHalf()*2*M_PI;
                            dirX = cos(angle);
                            dirY = sin(angle);
                            // Continue the loop, this just means that I'm re-orienting
                            // with a random new direction.
                        }
                        
                    }
                }
                else if (boundary==1) {
                    // See if I can walk all the way there, if not, try again. Give up at some point
                    int numberOfTries = 0;
                    int maxTries = 1000;
                    while (numberOfTries<maxTries) {
                        
                        if (posInBounce+100>lengthOfBounceList) {
                            bounceTimeValues = IncreaseSize(bounceTimeValues);
                            bounceDistance = IncreaseSize(bounceDistance);
                            bouncePoints = IncreaseSize(bouncePoints);
                            bounceTrackID = IncreaseSize(bounceTrackID);
                            lengthOfBounceList = bounceTimeValues.Length();
                        }
                        double needToTravel = length;
                        
                        // Starting point
                        bounceTimeValues(posInBounce) = timeV;
                        bounceDistance(posInBounce) = needToTravel;
                        bouncePoints(0,posInBounce) = xPixel*h+x0;
                        bouncePoints(1,posInBounce) = yPixel*h+y0;
                        bounceTrackID(posInBounce) = trackID;
                        posInBounce++;
                        // Direction in terms of pixels
                        double dirX = stepX/length;
                        double dirY = stepY/length;
                        // Now march in this direction until I leave the mask or
                        // reach the travel distance, whichever happens first
                        double step = 1.0;
                        while (needToTravel>0) {
                            if (step>needToTravel) step = needToTravel;
                            double checkX = xPixel+dirX*step;
                            double checkY = yPixel+dirY*step;
                            if (checkX>=0 && checkY>=0 && checkX<=maxI && checkY<=maxJ && distanceValues(round(checkX),round(checkY))<0) {
                                // This point is still inside the domain
                                xPixel = checkX;
                                yPixel = checkY;
                                //if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");
                                needToTravel -= step;
                                bounceTimeValues(posInBounce) = timeV;
                                bounceDistance(posInBounce) = needToTravel;
                                bouncePoints(0,posInBounce) = xPixel*h+x0;
                                bouncePoints(1,posInBounce) = yPixel*h+y0;
                                bounceTrackID(posInBounce) = trackID;
                                posInBounce++;
                            }
                            else {
                                // Hit the boundary, can't take this step. Need to change the direction
                                break;
                            }
                        }
                        
                        if (needToTravel<=0) break; // Worked
                        
                        // Hit the boundary, can't take this step. Need to change the direction
                        double angle = randGen.UniformHalf()*2*M_PI;
                        dirX = cos(angle);
                        dirY = sin(angle);
                        // Go back the starting point
                        xPixel = xPixelStart;
                        yPixel = yPixelStart;
                        // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");

                        stepX = randGen.Normal(0.0, scale);
                        stepY = randGen.Normal(0.0, scale);
                        length = sqrt(stepX*stepX+stepY*stepY); // Length of step in pixels.

                        numberOfTries++;
                    }
                    if (numberOfTries==maxTries) {
                        DTErrorMessage(""); //
                    }
                }
                else {
                    // Walk to the boundary and then stop
                    if (posInBounce+100>lengthOfBounceList) {
                        bounceTimeValues = IncreaseSize(bounceTimeValues);
                        bounceDistance = IncreaseSize(bounceDistance);
                        bouncePoints = IncreaseSize(bouncePoints);
                        bounceTrackID = IncreaseSize(bounceTrackID);
                        lengthOfBounceList = bounceTimeValues.Length();
                    }
                    double needToTravel = length;
                    
                    // Starting point
                    bounceTimeValues(posInBounce) = timeV;
                    bounceDistance(posInBounce) = needToTravel;
                    bouncePoints(0,posInBounce) = xPixel*h+x0;
                    bouncePoints(1,posInBounce) = yPixel*h+y0;
                    bounceTrackID(posInBounce) = trackID;
                    posInBounce++;
                    // Direction in terms of pixels
                    double dirX = stepX/length;
                    double dirY = stepY/length;
                    // Now march in this direction until I leave the mask or
                    // reach the travel distance, whichever happens first
                    double step = 1.0;
                    while (needToTravel>0) {
                        if (step>needToTravel) step = needToTravel;
                        double checkX = xPixel+dirX*step;
                        double checkY = yPixel+dirY*step;
                        if (checkX>=0 && checkY>=0 && checkX<=maxI && checkY<=maxJ && distanceValues(round(checkX),round(checkY))<0) {
                            // This point is still inside the domain
                            xPixel = checkX;
                            yPixel = checkY;
                            // if (xPixel<0 || yPixel<0 || xPixel>maxI || yPixel>maxJ || distanceValues(round(xPixel),round(yPixel))>0) DTErrorMessage("");
                            needToTravel -= step;
                            bounceTimeValues(posInBounce) = timeV;
                            bounceDistance(posInBounce) = needToTravel;
                            bouncePoints(0,posInBounce) = xPixel*h+x0;
                            bouncePoints(1,posInBounce) = yPixel*h+y0;
                            bounceTrackID(posInBounce) = trackID;
                            posInBounce++;
                        }
                        else {
                            // Hit the boundary, should stop
                            stopTrack = true;
                            break;
                            // Continue the loop, this just means that I'm re-orienting
                            // with a random new direction.
                        }
                    }
                }
            }
                        
            outputPoints(0,posInOutput) = x0 + xPixel*h;
            outputPoints(1,posInOutput) = y0 + yPixel*h;
            outputTrackID(posInOutput) = trackID;
            outputTimeValues(posInOutput) = timeV+1;
            posInOutput++;
            
            // Add to steps
            if (posInSteps==lengthOfStepsList) {
                stepsTimeValues = IncreaseSize(stepsTimeValues);
                stepsStartPoint = IncreaseSize(stepsStartPoint);
                stepsEndPoint = IncreaseSize(stepsEndPoint);
                stepsDx = IncreaseSize(stepsDx);
                stepsDy = IncreaseSize(stepsDy);
                stepsTrack = IncreaseSize(stepsTrack);
                lengthOfStepsList = stepsTimeValues.Length();
            }
            stepsTimeValues(posInSteps) = timeV;
            stepsStartPoint(0,posInSteps) = xPixelStart*h+x0;
            stepsStartPoint(1,posInSteps) = yPixelStart*h+y0;
            stepsEndPoint(0,posInSteps) = xPixel*h+x0;
            stepsEndPoint(1,posInSteps) = yPixel*h+y0;
            stepsDx(posInSteps) = (xPixel-xPixelStart)*h;
            stepsDy(posInSteps) = (yPixel-yPixelStart)*h;
            stepsTrack(posInSteps) = trackID;
            posInSteps++;
            
            if (stopTrack) break;
        }
    }
    

    // Table is a list of columns
    outputPoints = TruncateSize(outputPoints,2*posInOutput);
    outputTrackID = TruncateSize(outputTrackID,posInOutput);
    outputTimeValues = TruncateSize(outputTimeValues,posInOutput);

    MyGroup toReturn;
    
    // Create the table output
    toReturn.output = DTTable({
        CreateTableColumn("time",outputTimeValues),
        CreateTableColumn("point",DTPointCollection2D(outputPoints)),
        CreateTableColumn("track",outputTrackID)
    });
    
    // Create the table bounces
    bounceTimeValues = TruncateSize(bounceTimeValues,posInBounce);
    bounceDistance = TruncateSize(bounceDistance,posInBounce);
    bouncePoints = TruncateSize(bouncePoints,2*posInBounce);
    bounceTrackID = TruncateSize(bounceTrackID,posInBounce);

    toReturn.bounces = DTTable({
        CreateTableColumn("time",bounceTimeValues),
        CreateTableColumn("distance",bounceDistance),
        CreateTableColumn("point",DTPointCollection2D(bouncePoints)),
        CreateTableColumn("track",bounceTrackID)
    });

    // Create the table steps
    stepsTimeValues = TruncateSize(stepsTimeValues,posInSteps);
    stepsStartPoint = TruncateSize(stepsStartPoint,2*posInSteps);
    stepsEndPoint = TruncateSize(stepsEndPoint,2*posInSteps);
    stepsDx = TruncateSize(stepsDx,posInSteps);
    stepsDy = TruncateSize(stepsDy,posInSteps);
    stepsTrack = TruncateSize(stepsTrack,posInSteps);

    toReturn.steps = DTTable({
         CreateTableColumn("time",stepsTimeValues),
         CreateTableColumn("deltaX",stepsDx),
         CreateTableColumn("deltaY",stepsDy),
         CreateTableColumn("point_T",DTPointCollection2D(stepsStartPoint)),
         CreateTableColumn("point_T1",DTPointCollection2D(stepsEndPoint)),
         CreateTableColumn("TRACK_ID",stepsTrack)
     });


    return toReturn;
}
