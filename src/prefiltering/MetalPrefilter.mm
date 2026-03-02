//
// MetalPrefilter.mm - Metal GPU acceleration for MMseqs2 prefiltering
//

#include "MetalPrefilter.h"
#include "Debug.h"
#include "Util.h"
#include "FastSort.h"
#include "QueryMatcher.h"
#include <chrono>

#ifdef __APPLE__
#include "../../lib/libmetal/include/MetalMarv.h"

void runFilterOnMetal(Parameters & par, BaseMatrix * subMat,
                      DBReader<unsigned int> * qdbr, DBReader<unsigned int> * tdbr,
                      bool sameDB, DBWriter & resultWriter, EvalueComputation * evaluer,
                      QueryMatcherTaxonomyHook *taxonomyHook) {
    
    Debug(Debug::INFO) << "Initializing Metal GPU acceleration...\n";
    
    Debug::Progress progress(qdbr->getSize());
    const int querySeqType = qdbr->getDbtype();
    
    // Initialize MetalMarv with appropriate parameters
    size_t maxSeqCount = tdbr->getSize();
    size_t alphabetSize = subMat->alphabetSize;
    size_t maxSeqLength = par.maxSeqLen;
    size_t maxResults = par.maxResListLen;
    
    MetalMarv metalMarv(maxSeqCount, alphabetSize, maxSeqLength, maxResults);
    
    // Prepare database for Metal
    std::vector<char> database;
    std::vector<size_t> offsets;
    std::vector<int32_t> lengths;
    
    Debug(Debug::INFO) << "Loading target database into Metal...\n";
    
    size_t currentOffset = 0;
    for (size_t i = 0; i < tdbr->getSize(); i++) {
        unsigned int key = tdbr->getDbKey(i);
        char* data = tdbr->getData(i, 0);
        size_t length = tdbr->getEntryLen(i) - 1; // Remove null terminator
        
        offsets.push_back(currentOffset);
        lengths.push_back(length);
        
        database.insert(database.end(), data, data + length);
        currentOffset += length;
    }
    
    // Load database into Metal
    void* metalDb = metalMarv.loadDb(database.data(), offsets.data(), lengths.data(), database.size());
    metalMarv.setDb(metalDb);
    
    // Process queries
    std::vector<MetalMarv::Result> metalResults;
    metalResults.reserve(maxResults);
    for (size_t i = 0; i < maxResults; i++) {
        metalResults.emplace_back(0, 0, 0, 0);
    }
    std::string resultBuffer;
    resultBuffer.reserve(262144);
    
    #pragma omp parallel num_threads(par.threads)
    {
        unsigned int thread_idx = 0;
        #ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
        #endif
        
        Sequence qSeq(par.maxSeqLen, querySeqType, subMat, 0, false, par.compBiasCorrection);
        
        std::vector<int8_t> pssm(alphabetSize * par.maxSeqLen);
        std::vector<MetalMarv::Result> threadResults;
        threadResults.reserve(maxResults);
        for (size_t i = 0; i < maxResults; i++) {
            threadResults.emplace_back(0, 0, 0, 0);
        }
        std::string threadResultBuffer;
        threadResultBuffer.reserve(262144);
        
        #pragma omp for schedule(dynamic, 1)
        for (size_t id = 0; id < qdbr->getSize(); id++) {
            progress.updateProgress();
            
            unsigned int queryKey = qdbr->getDbKey(id);
            char *queryData = qdbr->getData(id, thread_idx);
            
            qSeq.mapSequence(id, queryKey, queryData, qdbr->getSeqLen(id));
            
            // Generate PSSM for query
            if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE)) {
                // Handle profile case
                memcpy(pssm.data(), queryData, alphabetSize * qSeq.L * sizeof(int8_t));
            } else {
                // Generate PSSM from sequence
                for (int i = 0; i < qSeq.L; i++) {
                    for (size_t aa = 0; aa < alphabetSize; aa++) {
                        pssm[aa * qSeq.L + i] = subMat->subMatrix[aa][qSeq.numSequence[i]];
                    }
                }
            }
            
            // Run Metal GPU alignment
            auto stats = metalMarv.scan(
                reinterpret_cast<const char*>(qSeq.numSequence),
                qSeq.L,
                pssm.data(),
                threadResults.data()
            );
            
            // Convert results to MMseqs2 format
            threadResultBuffer.clear();
            
            for (size_t i = 0; i < stats.results && i < par.maxResListLen; i++) {
                const auto& result = threadResults[i];
                
                if (result.score <= 0) continue;
                
                unsigned int targetKey = tdbr->getDbKey(result.id);
                
                // Calculate E-value
                double evalue = evaluer->computeEvalue(result.score, qSeq.L);
                
                if (evalue > par.evalThr) continue;
                
                // Format: targetKey score qEndPos dbEndPos evalue qLen dbLen
                int qLen = result.qEndPos + 1;
                int dbLen = result.dbEndPos + 1;
                
                threadResultBuffer.append(SSTR(targetKey));
                threadResultBuffer.append(1, '\t');
                threadResultBuffer.append(SSTR(result.score));
                threadResultBuffer.append(1, '\t');
                threadResultBuffer.append(SSTR(result.qEndPos));
                threadResultBuffer.append(1, '\t');
                threadResultBuffer.append(SSTR(result.dbEndPos));
                threadResultBuffer.append(1, '\t');
                threadResultBuffer.append(SSTR(evalue));
                threadResultBuffer.append(1, '\t');
                threadResultBuffer.append(SSTR(qLen));
                threadResultBuffer.append(1, '\t');
                threadResultBuffer.append(SSTR(dbLen));
                threadResultBuffer.append(1, '\n');
            }
            
            #pragma omp critical
            {
                resultWriter.writeData(threadResultBuffer.c_str(), threadResultBuffer.length(), queryKey, thread_idx);
            }
        }
    }
    
    Debug(Debug::INFO) << "Metal GPU prefiltering complete\n";
}

#else

void runFilterOnMetal(Parameters & par, BaseMatrix * subMat,
                      DBReader<unsigned int> * qdbr, DBReader<unsigned int> * tdbr,
                      bool sameDB, DBWriter & resultWriter, EvalueComputation * evaluer,
                      QueryMatcherTaxonomyHook *taxonomyHook) {
    Debug(Debug::ERROR) << "Metal support is only available on macOS\n";
    EXIT(EXIT_FAILURE);
}

#endif // __APPLE__