# source this before running the pipeline (lxplus, SND@LHC software)
source /cvmfs/sndlhc.cern.ch/SNDLHC-2025/Oct7/setUp.sh
export ALIBUILD_WORK_DIR=<path to your sndsw build>/sw      # e.g. the SNDSW build that provides SndlhcGeo
eval "$(alienv load sndsw/latest)"
