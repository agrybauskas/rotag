#!/bin/bash

pdbx_file=$(dirname "$0")/../inputs/libraries/serine-library-009.cif

rotag_library --unique-angles-only -t 5 ${pdbx_file}
