#include "computation.h"

#include <math.h>
#include "DTDataFile.h"
#include "DTDoubleArrayOperators.h"
#include "DTTable.h"
#include "DTUtilities.h"

struct MaskOverlap
{
    MaskOverlap() {}
    MaskOverlap(int ijIndex,int firstIndex,int secondIndex) : ij(ijIndex),first(firstIndex),second(secondIndex) {}
    int ij;
    int first,second;
    
    bool operator<(const MaskOverlap &x) const {return (first<x.first || (first==x.first && second<x.second) || (first==x.first && second==x.second && ij<x.ij));}
};

DTTable Computation(const DTTable &first,const DTTable &second)
{
    // firstMask
    //   DTTableColumnMask2D masks = first("firstMask");
    //   DTMask2D singleMask = paths(0);
    //   DTCharacterArray maskArray = singleMask.MaskArray(); // A binary mask (inefficient but easy)
    //   DTMask maskObject = singleMask.Mask(); // See DTMask.h for more info - compact
    //   DTMesh2DGrid grid = singleMask.Grid(); // Underlying grid information

    // secondMask
    //   DTTableColumnMask2D masks = second("secondMask");

    // Find the overlap
    // First start by going through the first column and labeling the row number
    DTTableColumnMask2D firstMask = first("firstMask");
    DTIntArray firstIntervals = firstMask.Intervals();
    DTIntArray firstStarts = firstMask.StartsOfIntervals();

    int m = int(firstMask.m());
    int n = int(firstMask.n());
    DTMutableIntArray positionInFirst(m,n);
    positionInFirst = -1;

    int row,rowCount = int(firstMask.NumberOfRows());
    for (row=0;row<rowCount;row++) {
        int startAt = firstStarts(row);
        int endAt = firstStarts(row+1);
        for (int interval=startAt;interval<endAt;interval++) {
            int startIJ = firstIntervals(0,interval);
            int endIJ = firstIntervals(1,interval);
            for (int ij=startIJ;ij<=endIJ;ij++) {
                positionInFirst(ij) = row;
            }
        }
    }
  
    int lenOfOverlaps = 100;
    int posInOverlaps = 0;
    DTMutableList<MaskOverlap> listOfOverlaps(lenOfOverlaps);
    
    // Go over the second match and gather information about overlaps
    DTTableColumnMask2D secondMask = second("secondMask");
    DTIntArray secondIntervals = secondMask.Intervals();
    DTIntArray secondStarts = secondMask.StartsOfIntervals();

    rowCount = int(secondMask.NumberOfRows());
    for (int secondRow=0;secondRow<rowCount;secondRow++) {
        int startAt = secondStarts(secondRow);
        int endAt = secondStarts(secondRow+1);
        for (int interval=startAt;interval<endAt;interval++) {
            int startIJ = secondIntervals(0,interval);
            int endIJ = secondIntervals(1,interval);
            for (int ij=startIJ;ij<=endIJ;ij++) {
                int firstRow = positionInFirst(ij);
                if (firstRow>=0) {
                    if (posInOverlaps==lenOfOverlaps) {
                        listOfOverlaps = IncreaseSize(listOfOverlaps,lenOfOverlaps);
                        lenOfOverlaps = int(listOfOverlaps.Length());
                    }
                    listOfOverlaps(posInOverlaps++) = MaskOverlap(ij,firstRow,secondRow);
                }
                positionInFirst(ij) = row;
            }
        }
    }
    
    // Find unique
    std::sort(listOfOverlaps.Pointer(),listOfOverlaps.Pointer()+posInOverlaps);
    
    // Now group them by unique index of first and second
    int compareFirst = -1;
    int compareSecond = -1;
    int lastIJ = -1;
    
    int lenOfSegments = 100;
    int posInSegments = 0;
    DTMutableIntArray outputSegments(2,lenOfSegments);
    int lenOfStarts = 100;
    int posInStarts = 0;
    int countInThisOverlap = 0;
    DTMutableIntArray outputSegmentStarts(lenOfStarts);
    DTMutableIntArray firstIndexList(lenOfStarts);
    DTMutableIntArray secondIndexList(lenOfStarts);
    DTMutableIntArray overlapAreaCount(lenOfStarts);
    int lenOfThisSegment = 0;

    for (int pairIndex=0;pairIndex<posInOverlaps;pairIndex++) {
        int firstRow = listOfOverlaps(pairIndex).first;
        int secondRow = listOfOverlaps(pairIndex).second;
        int ij = listOfOverlaps(pairIndex).ij;
        if (firstRow==compareFirst && secondRow==compareSecond) {
            // Continues
            countInThisOverlap++;
            if (ij==lastIJ+1 && ij/m==(lastIJ+1)/m) {
                // Continues the segment
                lastIJ = ij;
            }
            else {
                // The segment ended. Need to record that and start a new one
                outputSegments(1,posInSegments) = lastIJ;
                lenOfThisSegment += lastIJ-outputSegments(0,posInSegments)+1;
                posInSegments++;
                if (posInSegments==lenOfSegments) {
                    outputSegments = IncreaseSize(outputSegments,2*lenOfSegments);
                    lenOfSegments = int(outputSegments.n());
                }
                outputSegments(0,posInSegments) = ij;
                lastIJ = ij;
            }
        }
        else {
            // New index pair
            if (lastIJ>=0) {
                // Close the last segment, and start a new one
                outputSegments(1,posInSegments) = lastIJ;
                lenOfThisSegment += lastIJ-outputSegments(0,posInSegments)+1;
                overlapAreaCount(posInStarts-1) = lenOfThisSegment;
                posInSegments++;
                lenOfThisSegment = 0;
                if (posInSegments==lenOfSegments) {
                    outputSegments = IncreaseSize(outputSegments,2*lenOfSegments);
                    lenOfSegments = int(outputSegments.n());
                }
            }
            compareFirst = firstRow;
            compareSecond = secondRow;
            lastIJ = ij;
            outputSegments(0,posInSegments) = ij;
            outputSegmentStarts(posInStarts) = posInSegments;
            firstIndexList(posInStarts) = compareFirst;
            secondIndexList(posInStarts) = compareSecond;
            posInStarts++;
            if (posInStarts==lenOfStarts) {
                outputSegmentStarts = IncreaseSize(outputSegmentStarts,lenOfStarts);
                firstIndexList = IncreaseSize(firstIndexList,lenOfStarts);
                secondIndexList = IncreaseSize(secondIndexList,lenOfStarts);
                overlapAreaCount = IncreaseSize(overlapAreaCount,lenOfStarts);
                lenOfStarts = int(outputSegmentStarts.Length());
            }
        }
    }
    
    // Close the last segment
    outputSegments(1,posInSegments) = lastIJ;
    lenOfThisSegment += lastIJ-outputSegments(0,posInSegments)+1;
    posInSegments++;
    outputSegmentStarts(posInStarts) = posInSegments;
    overlapAreaCount(posInStarts-1) = lenOfThisSegment;

    // Trim the extra space
    outputSegments = TruncateSize(outputSegments,2*posInSegments);
    firstIndexList = TruncateSize(firstIndexList,posInStarts);
    secondIndexList = TruncateSize(secondIndexList,posInStarts);
    overlapAreaCount = TruncateSize(overlapAreaCount,posInStarts);
    outputSegmentStarts = TruncateSize(outputSegmentStarts,posInStarts+1);
    
    DTTable portionOfFirst = first.ExtractRows(firstIndexList);
    DTTable portionOfSecond = second.ExtractRows(secondIndexList);
    
    // Compute various counting columns
    int howManyRows = int(firstIndexList.Length());
    DTMutableIntArray countFirst(posInStarts);
    DTMutableIntArray countSecond(posInStarts);
    for (row=0;row<howManyRows;row++) {
        countFirst(row) = int(firstMask(firstIndexList(row)).Mask().NumberOfPoints());
        countSecond(row) = int(secondMask(secondIndexList(row)).Mask().NumberOfPoints());
    }

    // Table is a list of columns
    firstIndexList += 1;
    secondIndexList += 1;
    return DTTable({
        CreateTableColumn("firstRow",firstIndexList),
        portionOfFirst("firstMask"),
        CreateTableColumn("firstCount",countFirst),
        CreateTableColumn("secondRow",secondIndexList),
        portionOfSecond("secondMask"),
        CreateTableColumn("secondCount",countSecond),
        CreateTableColumn("overlap",firstMask.Grid(),outputSegments,outputSegmentStarts),
        CreateTableColumn("overlapCount",overlapAreaCount),
    });
}
