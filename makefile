##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of SDDPBlock                                                    #
#                                                                            #
#   Note that $(SMS++INC) is assumed to include any -I directive             #
#   corresponding to external libraries needed by SMS++, at least to the     #
#   extent in which they are needed by the parts of SMS++ used by SDDPBlock. #
#                                                                            #
#   Input:  $(CC)          = compiler command                                #
#           $(SW)          = compiler options                                #
#           $(SMS++INC)    = the -I$( core SMS++ directory )                 #
#           $(SMS++OBJ)    = the libSMS++ library itself                     #
#           $(StcBlkH)     = the .h files to include for StochasticBlock     #
#           $(StcBlkINC)   = the -I$( StochasticBlock source directory )     #
#           $(libStOptINC) = the -I$(include directories) for libStOpt       #
#           $(libOpenMPINC) = the options of the compiler for OpenMP         #
#           $(SDDPBkSDR)   = the directory where the source is               #
#                                                                            #
#   Output: $(SDDPBkOBJ)   = the final object(s) / library                   #
#           $(SDDPBkH)     = the .h files to include                         #
#           $(SDDPBkINC)   = the -I$( source directory )                     #
#                                                                            #
#                              Antonio Frangioni                             #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################


# macros to be exported - - - - - - - - - - - - - - - - - - - - - - - - - - -

SDDPBkOBJ = $(SDDPBkSDR)/obj/SDDPBlock.o $(SDDPBkSDR)/obj/SDDPSolver.o \
	$(SDDPBkSDR)/obj/SDDPGreedySolver.o \
	$(SDDPBkSDR)/obj/SDDPSimulationSolver.o \
	$(SDDPBkSDR)/obj/ParallelSDDPSolver.o

# note: USE_MPI mirrors the (default ON) CMake option of the same name: StOpt
# is built with MPI, so whoever drives an SDDP solve must initialize MPI,
# but for MSYS2, where the makefiles run on Windows, whose Boost has no
# Boost.MPI and whose StOpt is built without MPI [see tools/install_stopt.sh];
# $(SDDPBkMPILIB) are the libraries of MPI that the library of the module
# then needs [see makefile-c and makefile-s].
# $(libOpenMPINC) mirrors the OpenMP::OpenMP_CXX PUBLIC link of the CMake
# build [see extlib/makefile-libOpenMP]: the StOpt SDDP drivers are
# header-only templates, hence they parallelize (and the omp critical sections
# of ParallelSDDPSolver exist at all) only if the code that includes them is
# compiled with OpenMP enabled
ifeq ($(OS),Windows_NT)
SDDPBkMPI =
SDDPBkMPILIB =
else
SDDPBkMPI = -DUSE_MPI
SDDPBkMPILIB = -lmpi -lboost_mpi
endif

SDDPBkINC = -I$(SDDPBkSDR)/include $(SDDPBkMPI) $(libOpenMPINC)

SDDPBkH   = $(SDDPBkSDR)/include/SDDPBlock.h \
	$(SDDPBkSDR)/include/ScenarioSet.h \
	$(SDDPBkSDR)/include/ScenarioSimulator.h \
	$(SDDPBkSDR)/include/SDDPSolver.h \
	$(SDDPBkSDR)/include/SDDPGreedySolver.h \
	$(SDDPBkSDR)/include/SDDPSimulationSolver.h \
	$(SDDPBkSDR)/include/ParallelSDDPSolver.h

# the C++20 module smspp.sddpblock - - - - - - - - - - - - - - - - - - - - -
# [see makefile-mod of SMS++]

$(eval $(call SMSppMODrule,SDDPBk,$(SDDPBkSDR),SDDPBlock,smspp.sddpblock,\
	StcBlk))

# clean - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(SDDPBkOBJ) $(MILPBSDR)/*~

# dependencies: every .o from its .cpp + every recursively included .h- - - -

$(SDDPBkSDR)/obj/SDDPBlock.o: $(SDDPBkSDR)/src/SDDPBlock.cpp \
	$(SDDPBkSDR)/include/SDDPBlock.h \
	$(SDDPBkSDR)/include/ScenarioSet.h \
	$(SDDPBkSDR)/include/ScenarioSimulator.h $(StcBlkH) $(SMS++OBJ)
	$(CC) -c $(SDDPBkSDR)/src/SDDPBlock.cpp -o $@ $(SDDPBkINC) \
	$(StcBlkINC) $(SMS++INC) $(SW)

$(SDDPBkSDR)/obj/SDDPSolver.o: $(SDDPBkSDR)/src/SDDPSolver.cpp \
	$(SDDPBkSDR)/include/SDDPSolver.h $(SDDPBkSDR)/include/SDDPBlock.h \
	$(SDDPBkSDR)/include/ScenarioSet.h \
	$(SDDPBkSDR)/include/ScenarioSimulator.h $(StcBlkH) $(SMS++OBJ)
	$(CC) -c $(SDDPBkSDR)/src/SDDPSolver.cpp -o $@ $(SDDPBkINC) \
	$(StcBlkINC) $(libStOptINC) $(SMS++INC) $(SW)

$(SDDPBkSDR)/obj/SDDPGreedySolver.o: $(SDDPBkSDR)/src/SDDPGreedySolver.cpp \
	$(SDDPBkSDR)/include/SDDPGreedySolver.h \
	$(SDDPBkSDR)/include/SDDPBlock.h \
	$(SDDPBkSDR)/include/ScenarioSet.h \
	$(SDDPBkSDR)/include/ScenarioSimulator.h $(StcBlkH) $(SMS++OBJ)
	$(CC) -c $(SDDPBkSDR)/src/SDDPGreedySolver.cpp -o $@ $(SDDPBkINC) \
	$(StcBlkINC) $(SMS++INC) $(SW)

$(SDDPBkSDR)/obj/SDDPSimulationSolver.o: \
	$(SDDPBkSDR)/src/SDDPSimulationSolver.cpp \
	$(SDDPBkSDR)/include/SDDPSimulationSolver.h \
	$(SDDPBkSDR)/include/SDDPGreedySolver.h \
	$(SDDPBkSDR)/include/SDDPSolver.h $(SDDPBkSDR)/include/SDDPBlock.h \
	$(SDDPBkSDR)/include/ScenarioSet.h \
	$(SDDPBkSDR)/include/ScenarioSimulator.h $(StcBlkH) $(SMS++OBJ)
	$(CC) -c $(SDDPBkSDR)/src/SDDPSimulationSolver.cpp -o $@ \
	$(SDDPBkINC) $(StcBlkINC) $(libStOptINC) $(SMS++INC) $(SW)

$(SDDPBkSDR)/obj/ParallelSDDPSolver.o: \
	$(SDDPBkSDR)/src/ParallelSDDPSolver.cpp \
	$(SDDPBkSDR)/include/ParallelSDDPSolver.h \
	$(SDDPBkSDR)/include/SDDPSolver.h $(SDDPBkSDR)/include/SDDPBlock.h \
	$(SDDPBkSDR)/include/ScenarioSet.h \
	$(SDDPBkSDR)/include/ScenarioSimulator.h $(StcBlkH) $(SMS++OBJ)
	$(CC) -c $(SDDPBkSDR)/src/ParallelSDDPSolver.cpp -o $@ $(SDDPBkINC) \
	$(StcBlkINC) $(libStOptINC) $(SMS++INC) $(SW)

########################## End of makefile ###################################
