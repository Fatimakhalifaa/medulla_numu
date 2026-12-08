# setup.sh

# sl7
sh /exp/$(id -ng)/data/users/vito/podman/start_SL7dev_jsl.sh

# EL9
source /exp/$(id -ng)/data/users/vito/podman/setup_larbatch_el9.sh

# For ICARUS:
source /cvmfs/icarus.opensciencegrid.org/products/icarus/setup_icarus.sh

# Set up the required dependencies:
setup sbnana v10_01_02_01 -q e26:prof

# Build
setup cmake v3_27_4
cmake .. && make -j4 

# ICARUS
htgettoken -a htvaultprod.fnal.gov  -i icarus

httokensh -a htvaultprod.fnal.gov -i icarus -- /bin/bash

# Running in the grid
Use job id 85989373.0@jobsub01.fnal.gov to retrieve output
# Create Project
rm -fr /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext_test
python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_cvext.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext_test -b 10 --create-project

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numuCC_inclusive_contained.toml -p /pnfs/icarus/scratch/users/faabdalr/numu/numu_contained_ps -b 10 --create-project

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numuCC_inclusive_exiting.toml -p /pnfs/icarus/scratch/users/faabdalr/numu/numu_exiting_ps -b 10 --create-project

# Submit a test
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext_test -e icarus --test-job --branch feature/numu_analysis --memory 12000 --disk 30 --lifetime 2

# Submit all jobs
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30 --lifetime 10

python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/numu/numu_contained_ps -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/numu/numu_exiting_ps -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30 

# Verify the test output 
ls -lh /pnfs/icarus/scratch/users/faabdalr/nueCC_inclusive_all_ntest/output/

#Open the ROOT file and check for TTrees with entries:
# spack env
. /cvmfs/larsoft.opensciencegrid.org/spack-v0.22.0-fermi/setup-env.sh

# root
# - hljl7gy root@6.28.12%gcc@12.2.0 arch=linux-almalinux9-x86_64_v3
spack load /hljl7gy

root -l /nueCC_inclusive_ext_ntest/output/output_jobid0000.root

#Inside ROOT:
_file0->ls()
events->cd("NuMIFull")
selected->GetEntries()


# Monitor 
jobsub_q -G icarus --jobid <JOBID>
jobsub_q -G icarus --jobid 85359048.0@jobsub01.fnal.gov

condor_q 70076075 -name jobsub03.fnal.gov


# Merge output files
hadd -f /exp/icarus/data/users/faabdalr/medulla_output/NueCC_Inclusive.root /pnfs/icarus/scratch/users/faabdalr/NueCC_Inclusive/output/*.root



# Clone the medulla repository:
git clone https://github.com/justinjmueller/medulla.git medulla
cd medulla && git checkout v1.0.3
mkdir build && cd build

# Configure and build medulla:
setup cmake v3_27_4
cmake .. && make -j4


# Running the Selection
./selection/medulla /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_cvext.toml

### Contained Use job id 30630250.0@jobsub05.fnal.gov to retrieve output
### Exiting Use job id 94168349.0@jobsub02.fnal.gov to retrieve output
### Both


# Systematics
./build/systematics/run_systematics systematics/toml/NuMI_numu_CV_ext.toml
./build/systematics/run_systematics systematics/toml/NuMI_numu_Geant4.toml
./build/systematics/run_systematics systematics/toml/NuMI_numu_CV_ext_no_G4.toml
./build/systematics/to_gundam systematics/toml/NuMI_numu_to_gundam.toml

rm -fr /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_null
python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_null_cv.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_null -b 10 --create-project

# Submit a test
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_null -e icarus --test-job --branch feature/numu_analysis --memory 12000 --disk 30 

# Submit all jobs
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_null -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30 


python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_gain.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_gain -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_gain -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_coh.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_coh -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_coh -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_cath_bend.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_cath -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_cath -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30


python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_int.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_int -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_int -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_lifetime.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_liftime -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_liftime -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_wire_recomb.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_wire -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_wire -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_YZ_scint.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_scint -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_scint -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_G4.toml -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_G4 -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/cNew_med/numu_G4 -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

94712048.0@jobsub02.fnal.gov