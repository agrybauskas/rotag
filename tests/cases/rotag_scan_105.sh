#!/bin/bash

pdbx_file=$(dirname "$0")/../inputs/libraries/mg-with-sidechains-library-006.cif

rotag_scan -H --use-library ${pdbx_file}
