#!/usr/bin/env python

##############################################################################
#
# This script compares SCM RT output to baselines.
#
# Exit status: 0 if all RT output is identical to the baselines, 3 if some
# differs from (or has no) baseline, and 1 if some RT output is missing.
# Under GitHub Actions it also reports the cases that are not identical as
# an annotation: a warning, or an error if RT output is missing.
#
##############################################################################
import os
import sys
import rt_test_cases
from os.path import exists
import argparse
from plot_scm_out import plot_results

# Exit status. Differences use 3 because python itself exits with 1 on an
# uncaught exception and argparse with 2 on bad arguments.
EXIT_IDENTICAL = 0
EXIT_MISSING   = 1
EXIT_DIFFERS   = 3

#
parser = argparse.ArgumentParser()
parser.add_argument('-drt',  '--dir_rt',   help='Directory containing SCM RT output',              required=True)
parser.add_argument('-dbl',  '--dir_bl',   help='Directory containing SCM RT baselines',           required=True)
parser.add_argument('-np',   '--no_plots', help='flag to turn off generation of difference plots', required=False, action='store_true')
parser.add_argument('-r',    '--run_list', help='Run list of SCM SDFs and cases')

#
def parse_args():
    args      = parser.parse_args()
    dir_rt    = args.dir_rt 
    dir_bl    = args.dir_bl
    no_plots  = args.no_plots
    run_list   = args.run_list
    return (dir_rt, dir_bl, no_plots, run_list)

#
def main():

    (dir_rt, dir_bl, no_plots, run_list_name) = parse_args()
    run_list = getattr(rt_test_cases, run_list_name)

    #
    differ      = []   # RT output differs from its baseline
    no_baseline = []   # no baseline to compare with (e.g. a new test)
    no_output   = []   # RT output is missing (the test failed)
    for run in run_list:
        file_rt = dir_rt + "/" + run["case"]+"_"+run["suite"]+"/output.nc"
        file_bl = dir_bl + "/" + run["case"]+"_"+run["suite"]+"/output.nc"
        if exists(file_rt) and exists(file_bl):
            com = "cmp "+file_rt+" "+file_bl+" > logfile.txt"
            result = os.system(com)
            if (result != 0):
                message = "Output for "+run["case"]+"_"+run["suite"]+ " DIFFERS from baseline."
                if (not no_plots):
                    message += " Difference plots will be created."
                print(message)
                differ.append(run["case"]+"_"+run["suite"])
            else:
                print("Output for "+run["case"]+"_"+run["suite"]+ " is IDENTICAL to baseline")
            # end if

            # Create plots between RTs and baselines (only if differences exist)
            if (result != 0 and not no_plots):
                plot_files = plot_results(file_bl, file_rt)

                # Setup output directories for plots.
                result = os.system("mkdir -p scm_rt_out/"+run["case"]+"/"+run["suite"])

                # Archive plots.
                com = "mv"
                for plot_file in plot_files:
                    com = com + " " + plot_file
                # end if
                com = com + " scm_rt_out/" + run["case"] + "/" + run["suite"]
                result = os.system(com)
            # end if
        else:
            if not exists(file_rt):
                print("Output for "+run["case"]+"_"+run["suite"]+ " is MISSING from output")
                no_output.append(run["case"]+"_"+run["suite"])
            # end if
            if not exists(file_bl):
                print("Output for "+run["case"]+"_"+run["suite"]+ " is MISSING from baseline")
                no_baseline.append(run["case"]+"_"+run["suite"])
            # end if
        # end if
    # end for

    # Create tarball with plots.
    if (not no_plots):
        result = os.system('tar -cvf scm_rt_out.tar scm_rt_out/*')
    
    #
    if no_output:
        print("SOME TESTS ARE MISSING OUTPUT.")
        status = EXIT_MISSING
    elif differ or no_baseline:
        print("ALL TESTS PASSED, BUT OUTPUT DIFFERS FROM BASELINE.")
        status = EXIT_DIFFERS
    else:
        print("ALL TESTS PASSED, OUTPUT IS IDENTICAL.")
        status = EXIT_IDENTICAL
    # end if

    # GitHub has no yellow state for a job, so under GitHub Actions report the
    # cases that are not identical as an annotation on the job.
    if os.environ.get("GITHUB_ACTIONS") == "true":
        if no_output:
            print("::error title=RT output missing::" + ", ".join(no_output))
        elif differ or no_baseline:
            cases = differ + [case + " (no baseline)" for case in no_baseline]
            print("::warning title=RT output differs from baselines::" + str(len(cases)) + " of " +
                  str(len(run_list)) + " cases: " + ", ".join(cases))
        # end if
    # end if

    sys.exit(status)

#
if __name__ == '__main__':
    main()
