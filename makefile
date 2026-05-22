PRES_DIR = .
WORK_DIR = ./console
DIRG = ${PRES_DIR}/general
DIRR = ${PRES_DIR}/randomc
DIRS = ${PRES_DIR}/special
EXE  = ${WORK_DIR}/exe
VPATH = ${DIRG}:${DIRR}:${DIRS}

CC       = mpicxx
CPPFLAGS = -std=c++17 -qmkl -O3 -diag-disable=10441
CFLAGS   =
CXXFLAGS = $(CFLAGS)
COMPILE  = $(CC) $(CPPFLAGS) $(CXXFLAGS) -c

SRCS := $(wildcard ${DIRG}/*.cpp) $(wildcard ${DIRR}/*.cpp) $(wildcard ${DIRS}/*.cpp)
OBJS := $(patsubst %.cpp,%.o,$(SRCS))
DEPS := $(patsubst %.cpp,%.d,$(SRCS))

default: srun

srun: ${EXE}
	@echo '______________________________________________________________________________________________ sbatch _______'
	@echo ''
	@qsub ${WORK_DIR}/slurm.bscc.t6.txt
	@echo '_____________________________________________________________________________________________________________'
	@echo ''

qsub: ${EXE}
	@echo '_______________________________________________________________________________________________ qsub ________'
	@echo ''
	@qsub ${WORK_DIR}/qsub.dirac.batch.txt > ${WORK_DIR}/haha.job.txt
	@chmod +x ${WORK_DIR}/job.process.txt
	@${WORK_DIR}/job.process.txt
	@rm -rf ${WORK_DIR}/haha.job.txt
	@echo '_____________________________________________________________________________________________________________'
	@echo ''

${EXE}: compile $(DEPS) $(OBJS)
	@echo '_______________________________________________________________________________________________ link ________'
	@echo ''
	$(CC) $(CPPFLAGS) $(CXXFLAGS) -o ${EXE} $(OBJS) $(LIBS)

start:
	@echo '______________________________________________________________________________________________ start ________'
	@echo ''

explain:
	@echo '____________________________________________________________________________________________ explain ________'
	@echo ''
	@echo "the following information represents your prgram"
	@echo "final EXE name: $(EXE)"
	@echo "source files: $(SRCS)"
	@echo "object files: $(OBJS)"
	@echo "dependency files: $(DEPS)"

compile:
	@echo '____________________________________________________________________________________________ compile ________'
	@echo ''

%.d:%.cpp
	$(CC) -MM $(CPPFLAGS) $< > $@
	$(CC) -MM $(CPPFLAGS) $< | sed s/\\.o/\\.d/   >> $@

%.o:%.cpp
	$(COMPILE) -o $@ $<

clean:
	-rm -rf $(OBJS) $(DEPS) $(EXE)

clear:
#	-rm -rf bi/*
	-rm -rf io/*.txt
	-rm -rf yc.*
	-rm -rf Slurm.*

depend:$(DEPS)
	@echo "dependencies are now up-to-date."

-include $(DEPS)


