#ifndef MMSEQS_METALRESULT2MSA_H
#define MMSEQS_METALRESULT2MSA_H

#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "BaseMatrix.h"
#include "MultipleAlignment.h"
#include "PSSMCalculator.h"
#include "MsaFilter.h"

// Metal-accelerated MSA generation
void runResult2MSAOnMetal(
    Parameters &par,
    DBReader<unsigned int> *resultReader,
    DBReader<unsigned int> *queryDb,
    DBReader<unsigned int> *targetDb,
    DBReader<unsigned int> *queryHeaderDb,
    DBReader<unsigned int> *targetHeaderDb,
    DBWriter &writer,
    BaseMatrix *subMat,
    size_t maxSequenceLength,
    size_t maxSetSize
);

#endif // MMSEQS_METALRESULT2MSA_H