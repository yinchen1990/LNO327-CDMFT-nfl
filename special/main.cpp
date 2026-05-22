
#include "specs.h"
#include "prmtr.h"
#include "model.h"
#include "dmft.h"
#include "phy.h"

int main(int argc, char* argv[])
{
	using namespace std;
	MPI_Init(&argc, &argv);
	MyMpi mm;
	if (mm) cout << NAV(pwd()) << endl; 
	use_mkl(mm);
	if (mm) io_init();
	clock_t t_program_bgn;
	if (mm) TIME_BGN("program", t_program_bgn);
	Prmtr prmtr(mm);
	Model mdl(mm,prmtr);
	DMFT dmft(mm, prmtr, mdl);
    if (mm)	TIME_END("program", t_program_bgn);
    MPI_Finalize();
	return 0;
}