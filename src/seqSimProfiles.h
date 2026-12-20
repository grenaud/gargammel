/*
 * seqSimProfiles.h -- the quality profiles embedded in seqSim.
 *
 * The data (src/seqSimProfiles.cpp, generated from the .txt files in src/seqsim_profiles/
 * by src/seqsim_profiles/embed_profiles.pl) are the empirical quality-score
 * profiles of ART (art_illumina, MountRainier 2016-06-05), Copyright (c)
 * 2008-2016 Weichun Huang, distributed under the GNU GPL version 3 or later,
 * and the NovaSeq 6000, NovaSeq X, AVITI, BGISEQ-500 and DNBSEQ-G400 profiles
 * and error models (*errmodel) measured with seqProf on Genome in a Bottle HG002
 * data (see src/seqsim_profiles/README.md).
 *
 * Huang W, Li L, Myers JR, Marth GT. "ART: a next-generation sequencing read
 * simulator." Bioinformatics 28.4 (2012): 593-594.
 */
#ifndef SEQSIMPROFILES_H
#define SEQSIMPROFILES_H

#include <cstddef>

struct SeqSimEmbeddedProfile {
    const char*          name;     // file name in src/seqsim_profiles/, without .txt
                                   // (a quality profile, or an error model)
    const unsigned char* zdata;    // zlib (RFC 1950) compressed text
    size_t               zsize;    // compressed size
    size_t               rawsize;  // size once decompressed
};

extern const SeqSimEmbeddedProfile seqSimEmbeddedProfiles[];
extern const int seqSimNumEmbeddedProfiles;

#endif
