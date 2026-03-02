#ifndef MMSEQS_METALPREFILTER_H
#define MMSEQS_METALPREFILTER_H

#include "Parameters.h"
#include "BaseMatrix.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "EvalueComputation.h"
#include "QueryMatcherTaxonomyHook.h"
#include "Sequence.h"

void runFilterOnMetal(Parameters & par, BaseMatrix * subMat,
                      DBReader<unsigned int> * qdbr, DBReader<unsigned int> * tdbr,
                      bool sameDB, DBWriter & resultWriter, EvalueComputation * evaluer,
                      QueryMatcherTaxonomyHook *taxonomyHook);

#endif // MMSEQS_METALPREFILTER_H