
CXX      = g++ #-g
BAMTOOLS= $(realpath ../bamtools/)
LIBGAB= $(realpath ../libgab/)

# The flags given by the user or the packaging system (environment or command
# line), before the ones below are appended: seqSim is built with these and
# its own, not with the libgab/bamtools ones.
USER_CPPFLAGS := $(CPPFLAGS)
USER_CXXFLAGS := $(CXXFLAGS)
USER_LDFLAGS  := $(LDFLAGS)

CXXFLAGS +=  -std=c++0x -Wall -lm -O3 -lz -I${LIBGAB} -I${LIBGAB}/gzstream/ -I${BAMTOOLS}/src/  -c
LDFLAGS  += ${LIBGAB}/FastQObj.o  ${LIBGAB}/FastQParser.o ${LIBGAB}/PutProgramInHeader.o ${BAMTOOLS}/build/src/libbamtools.a  ${LIBGAB}/libgab.a ${LIBGAB}/gzstream/libgzstream.a -lm -lz

# STATIC=1 links the binaries against the static libc/libstdc++/libz instead of
# the shared ones, so they can be copied to a machine that has neither.  Only
# the link needs it, the objects are the same either way, which is why this is
# in LDFLAGS and not in CXXFLAGS.  Build it with "make static" from the top
# level rather than setting this by hand, so that art_illumina is built the
# same way.
ifdef STATIC
LDFLAGS  += -static
endif

BINARIES = fragSim deamSim adptSim fasta2fastas damage_patterns2prof mapDamage2prof seqSim seqProf


all: $(BINARIES)

# seqSim needs a C++11 compiler and zlib, nothing else: no libgab, no
# bamtools, no GSL.  "make -C src seqSim" builds it on its own, and
# "make -C src seqSim STATIC=1" a static binary.  To cross-compile, pass the
# compiler, e.g. "make -C src seqSim CXX=aarch64-linux-gnu-g++ STATIC=1" (after
# a "make -C src clean-seqSim" if objects for another architecture are there).
# -ffp-contract=off keeps the floating point identical on every architecture,
# so it comes after the CPPFLAGS, CXXFLAGS and LDFLAGS from the environment
# (Debian hardening flags, conda's -I/-L $PREFIX ...), which are honored.
SEQSIM_CXXFLAGS = -std=c++11 -O3 -Wall $(USER_CPPFLAGS) $(USER_CXXFLAGS) -ffp-contract=off
SEQSIM_LDFLAGS  = $(USER_LDFLAGS) -pthread -lz
ifdef STATIC
SEQSIM_LDFLAGS += -static
endif

seqSim.o:	seqSim.cpp seqSimProfiles.h
	${CXX} ${SEQSIM_CXXFLAGS} -c seqSim.cpp

seqSimProfiles.o:	seqSimProfiles.cpp seqSimProfiles.h
	${CXX} ${SEQSIM_CXXFLAGS} -c seqSimProfiles.cpp

seqSim:	seqSim.o seqSimProfiles.o
	${CXX} $(USER_CXXFLAGS) -o $@ $^ $(SEQSIM_LDFLAGS)

# seqSimProfiles.cpp is generated from the profiles in seqsim_profiles/ and
# kept in the repository, so that building needs no perl; regenerate it with
# "make -C src profiles" after changing a profile.
profiles:
	perl seqsim_profiles/embed_profiles.pl > seqSimProfiles.cpp.tmp && mv seqSimProfiles.cpp.tmp seqSimProfiles.cpp

clean-seqSim:
	rm -f seqSim.o seqSimProfiles.o seqSim

# The objects are reused, but the binaries have to be relinked, and they are
# already up to date with respect to them after an ordinary build.
static:
	rm -f $(BINARIES)
	$(MAKE) all STATIC=1

adptSim.o:	adptSim.cpp
	${CXX} ${CXXFLAGS} adptSim.cpp

adptSim:	adptSim.o 
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

fragSim.o:	fragSim.cpp
	${CXX} ${CXXFLAGS} fragSim.cpp

fragSim:	fragSim.o 
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

deamSim.o:	deamSim.cpp
	${CXX} ${CXXFLAGS} deamSim.cpp

deamSim:	deamSim.o 
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

damage_patterns2prof.o:	damage_patterns2prof.cpp
	${CXX} ${CXXFLAGS} damage_patterns2prof.cpp

damage_patterns2prof:	damage_patterns2prof.o 
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

mapDamage2prof.o:	mapDamage2prof.cpp
	${CXX} ${CXXFLAGS} mapDamage2prof.cpp

mapDamage2prof:	mapDamage2prof.o 
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

fasta2fastas.o:	fasta2fastas.cpp
	${CXX} ${CXXFLAGS} fasta2fastas.cpp

fasta2fastas:	fasta2fastas.o 
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

seqProf.o:	seqProf.cpp
	${CXX} ${CXXFLAGS} seqProf.cpp

seqProf:	seqProf.o
	${CXX} -o $@ $^ $(LDLIBS) $(LDFLAGS)

clean : clean-seqSim
	rm -f fragSim.o fragSim deamSim.o deamSim damage_patterns2prof.o damage_patterns2prof mapDamage2prof.o mapDamage2prof adptSim.o adptSim fasta2fastas.o fasta2fastas seqProf.o seqProf

.PHONY: all static clean clean-seqSim profiles

