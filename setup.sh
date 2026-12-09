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

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_contained.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_contained -b 10 --create-project

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_exiting.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_exiting -b 10 --create-project

# Submit a test
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext_test -e icarus --test-job --branch feature/numu_analysis --memory 12000 --disk 30 --lifetime 2

# Submit all jobs
python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_cvext.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cvext -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30 

# contained
python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_contained.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_contained -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_contained -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30

# exiting
python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_exiting.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_exiting -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_exiting -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30 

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

### Contained Use job id 87725814.0@jobsub01.fnal.gov to retrieve output
### Exiting Use job id 30982936.0@jobsub04.fnal.gov to retrieve output
### Both Use job id 31206638.0@jobsub05.fnal.gov to retrieve output


# Systematics
./build/systematics/run_systematics systematics/toml/NuMI_numu_CV_ext.toml
./build/systematics/run_systematics systematics/toml/NuMI_numu_Geant4.toml
./build/systematics/run_systematics systematics/toml/NuMI_numu_CV_ext_no_G4.toml
./build/systematics/to_gundam systematics/toml/NuMI_numu_to_gundam.toml

rm -fr /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_null
python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_null_cv.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_null -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_null -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30 
Use job id 73018319.0@jobsub03.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_gain.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_gain -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_gain -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 30982937.0@jobsub04.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_coh.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_coh -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_coh -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 94717701.0@jobsub02.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_cath_bend.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cath -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_cath -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 87725815.0@jobsub01.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_int.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_int -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_int -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 73018322.0@jobsub03.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_lifetime.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_lifetime -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_lifetime -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 87725858.0@jobsub01.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_wire_recomb.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_wire -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_wire -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 73018330.0@jobsub03.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_YZ_scint.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_scint -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_scint -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 30982968.0@jobsub04.fnal.gov to retrieve output

python3 batch/medulla.py -t /exp/icarus/data/users/fatima/medulla_numu/selection/toml/numu_G4.toml -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_G4 -b 10 --create-project
python3 batch/medulla.py -p /pnfs/icarus/scratch/users/faabdalr/medulla_output/numu/numu_G4 -e icarus --launch-jobs --branch feature/numu_analysis --memory 12000 --disk 30
Use job id 73018759.0@jobsub03.fnal.gov to retrieve output


O=/pnfs/icarus/scratch/users/faabdalr/medulla_output
S=/exp/icarus/data/users/fatima/medulla_output

cd $O/numu/numu_G4/output       && hadd -f -j 8 $S/numu/selection/numu_G4.root        output_jobid*.root
cd $O/numu/numu_cvext/output    && hadd -f -j 8 $S/numu/selection/numu_cvext.root     output_jobid*.root
cd $O/numu/numu_exiting/output  && hadd -f -j 8 $S/numu/selection/numu_exiting.root   output_jobid*.root
cd $O/numu/numu_contained/output && hadd -f -j 8 $S/numu/selection/numu_contained.root output_jobid*.root


# numu
cd /exp/icarus/data/users/fatima/medulla_output/numu/selection
FILES=$(ls *.root | grep -v -e G4 -e uncorrected -e contained -e exiting -e numu_xsec_det)
echo "$FILES"                                   # check the list before merging
hadd -f -j 8 numu_xsec_det.root $FILES


$ S=/exp/icarus/data/users/fatima/medulla_output/numu/selection
[faabdalr@icarusgpvm03 toml]$ cp $S/numu_xsec_det.root $S/numu_xsec_det_before_pana.root
'/exp/icarus/data/users/fatima/medulla_output/numu/selection/numu_xsec_det.root' -> '/exp/icarus/data/users/fatima/medulla_output/numu/selection/numu_xsec_det_before_pana.root'
[faabdalr@icarusgpvm03 toml]$ nohup python3 -u add_muon_p_ana.py $S/numu_xsec_det.root > add_pana_xsec_det.log 2>&1 & echo $!
[1] 1694353
1694353


# 1. Is the process still running? No output means it has finished.
ps -p 1694353 -o pid,etime,cmd

# 2. Progress: the script prints one line per directory as it finishes.
tail -f add_pana_xsec_det.log       # Ctrl-C to stop watching

# 3. Once finished: the number of directories processed, and any problems
grep -c "with proxy momentum" add_pana_xsec_det.log
grep -iE "error|traceback|missing|skipped" add_pana_xsec_det.log


python3 - <<'EOF'
import ROOT
f = ROOT.TFile.Open("/exp/icarus/data/users/fatima/medulla_output/numu/selection/numu_xsec_det.root")
for k in f.Get("events").GetListOfKeys():
    t = f.Get(f"events/{k.GetName()}/selected")
    if not t: continue
    names = [b.GetName() for b in t.GetListOfBranches()]
    print(k.GetName(), t.GetEntries(), "reco_leading_muon_p_ana" in names,
          t.GetEntries("reco_leading_muon_p_from_proxy==1"))
EOF


cat add_pana_xsec_det.log | awk '{print $1, $2, $5}' | sed 's|.*root:||'
grep -iE "error|traceback|missing|skipped" add_pana_xsec_det.log


A small cross-check that the fallback did what we intended, so data's _ana equals reco_leading_muon_p exactly:
python3 - <<'EOF'
import ROOT
f = ROOT.TFile.Open("/exp/icarus/data/users/fatima/medulla_output/numu/selection/numu_xsec_det.root")
for d in ("data", "offbeam", "cv"):
    t = f.Get(f"events/{d}/selected")
    print(d, t.GetEntries("reco_leading_muon_p_ana != reco_leading_muon_p"),
          t.GetEntries("reco_leading_muon_containment != 1"))
EOF
