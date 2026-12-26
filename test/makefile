##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of the SDDPBlock tests                                          #
#                                                                            #
#                             Antonio Frangioni                              #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################

# the executables built here
NAMES = SDDPBlock_test

# basic directory
DIR = .

# compiler
CC = clang++

# common flags
COMMON_SW = -std=c++20 $(SMSppSWERR) -Wno-enum-compare

# debug switches
SW_DEBUG = -g3 $(SMSppSWDBG) -fno-inline $(COMMON_SW)

# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# default target - build in release mode
default: SW = $(SW_RELEASE)
default: $(addprefix $(DIR)/,$(NAMES))

# debug target - build in debug mode
debug: SW = $(SW_DEBUG)
debug: $(addprefix $(DIR)/,$(NAMES))

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -

# SMS++
SMS++SDR = ../../SMS++
include $(SMS++SDR)/lib/makefile-inc

# SDDPBlock (brings StochasticBlock in input)
SDDPBkSDR = ..
include $(SDDPBkSDR)/makefile-s

# main module (linking phase) - - - - - - - - - - - - - - - - - - - - - - - -

# object files
MOBJ =  $(SDDPBkOBJ) $(SMS++OBJ)

# libraries
MLIB =  $(SDDPBkLIB) $(SMS++LIB)

$(DIR)/SDDPBlock_test: $(MOBJ) $(DIR)/test.o
	$(CC) -o $@ $(DIR)/test.o $(MOBJ) $(MLIB) $(SW)

# dependencies: every .o from its .cpp + every recursively included .h- - - -

# include directives
MINC =  $(SMS++INC) $(SDDPBkINC)

# includes
MH =    $(SMS++H) $(SDDPBkH)

# compile command
$(DIR)/%.o: $(DIR)/%.cpp $(MH)
	$(CC) -c $< -o $@ $(MINC) $(SW)

# clean target
clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(addprefix $(DIR)/,$(NAMES))

# phony targets
.PHONY: default debug clean

############################ End of makefile #################################
