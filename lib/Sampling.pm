package Sampling;

use strict;
use warnings;

use Exporter qw( import );
our @EXPORT_OK = qw( halton_sequence
                     random_sequence
                     rand_sweep_bond_parameters
                     sample_bond_parameters
                     sample_bond_parameters_qs_parsing );

use List::Util qw( uniq );
use Math::Prime::Util qw( primes );
use POSIX;

use BondParameters qw( alt_bond_parameter_names
                       combine_bond_and_energy
                       default_bond_parameter_values
                       detect_bond_parameter_type );
use Version qw( $VERSION );

our $VERSION = $VERSION;

# --------------------------------- Sampling ---------------------------------- #

#
# Produces bond parameter values that are separated by even intervals.
# Input:
#     $bond_parameter_ranges - boundary between which bond parameters can be
#     sampled;
#     $sampling_count - sampling count;
#     $bond_parameter_shift - used when the values have to be moved by certain
#     value;
#     $inclusive_start - inclusive range start and related to mathematical
#     notation (0, 2];
#     $inclusive_end -
#     $inclusive_end - inclusive range end and related to mathematical notation
#     [0, 2).
# Output:
#     \@bond_parameter_values - sampled bond parameter values.
#

sub sample_bond_parameters
{
    my ( $bond_parameter_ranges, $sampling_count, $inclusive_start,
         $inclusive_end ) = @_;

    $sampling_count = ! $sampling_count ? 1 : $sampling_count;

    $inclusive_start //= 1;
    $inclusive_end //= 1;

    my @bond_parameter_values;

    my $min_value = $bond_parameter_ranges->[0][0];
    my $max_value = $bond_parameter_ranges->[0][1];

    my $updated_sampling_count =
        $sampling_count +
        ( $inclusive_start && $inclusive_end && $sampling_count > 1 ? -1 : 0 );
    my $small_change =
        ( $max_value - $min_value ) / $updated_sampling_count;

    my $sampling_adjustment = 0;
    if( ! $inclusive_start && ! $inclusive_end ) {
        $sampling_adjustment = $small_change / 2;
    } elsif( ! $inclusive_start ) {
        $sampling_adjustment = $small_change;
    }

    @bond_parameter_values =
        map { $min_value + $_ * $small_change + $sampling_adjustment }
            ( 0..$sampling_count - 1 );

    return \@bond_parameter_values;
}

sub rand_sweep_bond_parameters
{
    my ( $parameters, $atom_site, $bond_parameters, $options ) = @_;

    my ( $rand_step, $rand_seed, $origin_bond_parameters ) =
        ( $options->{'rand_step'},
          $options->{'rand_seed'},
          $options->{'origin_bond_parameters'} );
    my $pi = $parameters->{'_[local]_constants'}{'pi'};

    my ( $any_key ) =
        grep { $atom_site->{$_}{'group_PDB'} ne 'HETATM' }
        keys %{ $atom_site };
    my $residue_name = $atom_site->{$any_key}{'label_comp_id'};

    my @bond_parameter_names =
        sort { $origin_bond_parameters->{$a}{'order'} <=>
               $origin_bond_parameters->{$b}{'order'} ||
               $origin_bond_parameters->{$a}{'rank'} <=>
               $origin_bond_parameters->{$b}{'rank'} ||
               $a cmp $b }
        keys %{ $origin_bond_parameters };

    my @ranges = ();
    my @units = ();
    for my $bond_parameter_name ( @bond_parameter_names ) {
        my $default_allowed_bond_parameters =
            default_bond_parameter_values(
                   $parameters,
                   $bond_parameters,
                   $residue_name,
                   $bond_parameter_name,
                   $options );

        my $units = $default_allowed_bond_parameters->{'units'};
        my $from =
            $units eq 'degrees' ?
            $default_allowed_bond_parameters->{'from'} * $pi / 180.0 :
            $default_allowed_bond_parameters->{'from'};
        my $to =
            $units eq 'degrees' ?
            $default_allowed_bond_parameters->{'to'} * $pi / 180.0 :
            $default_allowed_bond_parameters->{'to'};

        push @ranges, [ $from, $to ];
        push @units, $units;
    }

    my @rand_bond_parameters =
        @{ random_sequence( \@ranges, $rand_step, $rand_seed ) };

    my $id = 1;
    my $rotamer_id = 1;
    my %bond_parameters = ();
    for my $rand_i ( 0..$#rand_bond_parameters ) {
        for my $name_i ( 0..$#{ $rand_bond_parameters[$rand_i] } ) {
            my $name = $bond_parameter_names[$name_i];
            my $atom_ids = $origin_bond_parameters->{$name}{'atom_ids'};
            my $first_atom_id = $atom_ids->[0];
            my $units = $units[$name_i];
            my $value = $rand_bond_parameters[$rand_i][$name_i];
            $bond_parameters{$id} = {
                'id' => $id,
                'rotamer_id' => $rotamer_id,
                'label_comp_id' => $atom_site->{$first_atom_id}{'label_comp_id'},
                'label_asym_id' => $atom_site->{$first_atom_id}{'label_asym_id'},
                'label_alt_id' => $atom_site->{$first_atom_id}{'label_alt_id'},
                'auth_asym_id' => $atom_site->{$first_atom_id}{'auth_asym_id'},
                'pdbx_PDB_model_num' =>
                    $atom_site->{$first_atom_id}{'pdbx_PDB_model_num'},
                'auth_seq_id' => $atom_site->{$first_atom_id}{'auth_seq_id'},
                'label_seq_id' => $atom_site->{$first_atom_id}{'label_seq_id'},
                'atom_ids' => $atom_ids,
                'type' => $name,
                'units' => $units eq 'degrees' ? 'radians' : $units,
                'value' => $value
            };
            $id++;
        }
        $rotamer_id++;
    }

    my $bond_parameter_comb =
        combine_bond_and_energy( $parameters, \%bond_parameters );

    return $bond_parameter_comb;
}

#
# Parses query strings and generates data structure suited for generating
# rotamers.
# Input:
#     $query_strings - query strings.
#     E.g. '0..36.0..360.0', '0..18.0..180.0', '0..90.0', 'chi1=0..36.0',
#          'chi1=90.0..90.0, chi2=0.0..10.0..360.0'.
# Output:
#     %bond_parameters - data structure describing bond_parameters:
#     { 'SER' => { 'chi1' => [ 0.0, 1.0, 2.0 ], ... } }.
#

sub sample_bond_parameters_qs_parsing
{
    my ( $parameters, $query_strings, $options ) = @_;

    my ( $in_radians, $legacy_grammar, $include_hetatoms ) =
        ( $options->{'in_radians'},
          $options->{'legacy_grammar'},
          $options->{'include_hetatoms'} );

    $legacy_grammar //= 0;
    $include_hetatoms //= 0;

    my $rotatable_residue_names =
        $parameters->{'_[local]_rotatable_residue_names'};

    $query_strings =~ s/\s//g;

    # Defines the parameters from the query.
    my $residue_names_regexp = join '|', @{ $rotatable_residue_names };
    my $bond_parameter_regexp = '[A-Za-z0-9\-\.\*]+';
    my $float_regexp = '-?\d+(?:\.\d+)?';
    my $float_pos_regexp = '\d+(?:\.\d+)?';
    my $step_only_regexp =
        $legacy_grammar ? ${float_pos_regexp} : "\\.\\.(${float_pos_regexp})\\.\\.";

    my %bond_parameters = ();
    for my $query_string ( split /;/, $query_strings ) {
        my $residue_names;
        my $bond_parameter_string;

        my @query_string_decomposed = split /:/, $query_string;
        if( scalar @query_string_decomposed == 2 ) {
            if( $query_string =~ m/^((?:${residue_names_regexp})(?:,(?:${residue_names_regexp}))*):(.+)$/i ) {
                $residue_names = [ split /,/, uc( $1 ) ];
                $bond_parameter_string = $2;
            } else {
                die "Syntax '$query_string' is incorrect\n";
            }
        } elsif( scalar @query_string_decomposed == 1 ) {
            $bond_parameter_string = $query_string;
        } else {
            die "Syntax '$query_string' is incorrect\n";
        }

        $residue_names //= [ "*" ];
        $bond_parameter_string //= "";

        for my $bond_parameter_query ( split /,/, $bond_parameter_string ) {
            my $bond_parameter_name;
            my $bond_parameter_start;
            my $bond_parameter_step;
            my $bond_parameter_end;

            if( $bond_parameter_query =~ m/^(${bond_parameter_regexp})=(${float_regexp})\.\.(${float_pos_regexp})\.\.(${float_regexp})$/ ) {
                ( $bond_parameter_name,
                  $bond_parameter_start,
                  $bond_parameter_step,
                  $bond_parameter_end ) = ( $1, $2, $3, $4 );
            } elsif( $bond_parameter_query =~ m/^(${bond_parameter_regexp})=(${float_regexp})\.\.(${float_regexp})$/ ) {
                ( $bond_parameter_name,
                  $bond_parameter_start,
                  $bond_parameter_end ) = ( $1, $2, $3 );
            } elsif( $bond_parameter_query =~ m/^(${bond_parameter_regexp})=${step_only_regexp}$/ ) {
                ( $bond_parameter_name, $bond_parameter_step ) = ( $1, $2 );
            } elsif( $bond_parameter_query =~ m/^(${bond_parameter_regexp})=(${float_regexp}|\!)$/ ) {
                if( $2 =~ m/^\!$/ ) {
                    # HACK: special value as all the steps have to be positive
                    # integer. It is set to -1 in order to make default values
                    # later.
                    ( $bond_parameter_name, $bond_parameter_step ) = ( $1, -1 );
                } else {
                    ( $bond_parameter_name,
                      $bond_parameter_start,
                      $bond_parameter_step,
                      $bond_parameter_end ) = ( $1, $2, 1.0, $2 + 1.0 );
                }
            } elsif( $bond_parameter_query =~ m/^(${float_regexp})\.\.(${float_pos_regexp})\.\.(${float_regexp})$/ ) {
                ( $bond_parameter_start,
                  $bond_parameter_step,
                  $bond_parameter_end ) = ( $1, $2, $3 );
            } elsif( $bond_parameter_query =~ m/^(${float_regexp})\.\.(${float_regexp})$/ ) {
                ( $bond_parameter_start, $bond_parameter_end ) = ( $1, $2 );
            } elsif( $bond_parameter_query =~ m/^${step_only_regexp}$/ ) {
                ( $bond_parameter_step ) = ( $1 );
            } elsif( $bond_parameter_query =~ m/^(${float_regexp}|\!)$/ ) {
                if( $1 =~ m/^\!$/ ) {
                    # HACK: special value as all the steps have to be positive
                    # integer. It is set to -1 in order to make default values
                    # later.
                    $bond_parameter_step = -1;
                } else {
                    ( $bond_parameter_start,
                      $bond_parameter_step,
                      $bond_parameter_end ) = ( $1, 1.0, $1 + 1.0 );
                }
            } else {
                die "Syntax '$bond_parameter_query' is incorrect\n";
            }

            $bond_parameter_name //= '*-*-*-*';
            $bond_parameter_start //= '*';
            $bond_parameter_step //= '*';
            $bond_parameter_end //= '*';

            my $bond_parameter_values = determine_bond_parameter_values(
                $parameters,
                $bond_parameter_name,
                $bond_parameter_start,
                $bond_parameter_step,
                $bond_parameter_end,
                { 'in_radians' => $in_radians }
            );

            my ( $bond_parameter_type ) =
                detect_bond_parameter_type( $bond_parameter_name );

            for my $residue_name ( @{ $residue_names } ) {
                $bond_parameters{$residue_name}{$bond_parameter_name} = {
                    'from' => $bond_parameter_start,
                    'step' => $bond_parameter_step,
                    'to' => $bond_parameter_end,
                    'values' => $bond_parameter_values,
                    'type' => $bond_parameter_type,
                    'units' => (
                        $bond_parameter_type eq 'bond_length' ?
                        'angstroms' :
                        ( $in_radians ? 'radians' : 'degrees' )
                    )
                };
            }
        }
    }

    # Resolves the rest of the missing parameters according to those that are
    # resolved.
    resolve_bond_parameters( $parameters,
                             \%bond_parameters,
                             { 'in_radians' => $in_radians } );

    for my $residue_name ( keys %bond_parameters ) {
        for my $bond_parameter_name ( keys %{ $bond_parameters{$residue_name} } ) {
            my ( $bond_parameter_start,
                 $bond_parameter_step,
                 $bond_parameter_end ) =
                map { $bond_parameters{$residue_name}{$bond_parameter_name}{$_} }
                    ( 'from', 'step', 'to' );
            my $bond_parameter_values = determine_bond_parameter_values(
                $parameters,
                $bond_parameter_name,
                $bond_parameter_start,
                $bond_parameter_step,
                $bond_parameter_end,
                { 'in_radians' => $in_radians }
            );
            $bond_parameters{$residue_name}{$bond_parameter_name}{'values'} =
                $bond_parameter_values;
        }
    }

    return \%bond_parameters;
}

sub determine_bond_parameter_values
{
    my ( $parameters, $bond_parameter_name, $bond_parameter_start,
         $bond_parameter_step, $bond_parameter_end, $options ) = @_;

    return [] if $bond_parameter_step =~ m/^-\d+$/g;

    return if $bond_parameter_start eq '*' ||
              $bond_parameter_step eq '*' ||
              $bond_parameter_end eq '*';

    my ( $in_radians ) = ( $options->{'in_radians'} );

    my $pi = $parameters->{'_[local]_constants'}{'pi'};

    my ( $bond_parameter_type ) =
        detect_bond_parameter_type( $bond_parameter_name );
    my $bond_parameter_count =
        int( ( $bond_parameter_end - $bond_parameter_start ) /
             $bond_parameter_step );
    my $bond_parameter_count_ceil =
        ceil( ( $bond_parameter_end - $bond_parameter_start ) /
              $bond_parameter_step );

    my $inclusive_start = 1;
    my $inclusive_end = 1;

    if( $bond_parameter_type eq 'dihedral_angle' ||
        $bond_parameter_count_ceil > $bond_parameter_count ) {
        $bond_parameter_end =
            $bond_parameter_start +
            $bond_parameter_count_ceil * $bond_parameter_step;
        $inclusive_end = 0;
    }

    # The changed bond parameter count is related to inclusive range ends for
    # bond angle and bond length changes. It has to be changed in order to get
    # values on the edges of the range.
    if( $bond_parameter_type ne 'dihedral_angle' &&
        $bond_parameter_count > 1 ) {
        $bond_parameter_count++;
    }

    my $start_value;
    my $end_value;
    if( ( $bond_parameter_type eq 'dihedral_angle' ||
          $bond_parameter_type eq 'bond_angle' ) &&
        ! $in_radians ) {
        $start_value = $bond_parameter_start * $pi / 180.0;
        $end_value = $bond_parameter_end * $pi / 180.0;
    } else {
        $start_value = $bond_parameter_start;
        $end_value = $bond_parameter_end;
    }

    my $values = sample_bond_parameters(
        [ [ $start_value, $end_value ] ],
        $bond_parameter_count, $inclusive_start, $inclusive_end
    );

    return $values;
}

sub resolve_bond_parameters
{
    my ( $parameters, $bond_parameters, $options ) = @_;

    my ( $in_radians ) = ( $options->{'in_radians'} );

    my $bond_parameter_restraints =
        $parameters->{'_[local]_bond_parameter_restraints'};

    my %default_bond_parameters;
    for my $residue_name ( sort keys %{ $bond_parameter_restraints } ) {
        for my $bond_parameter_name (
            sort keys %{ $bond_parameter_restraints->{$residue_name} } ) {
            my ( $bond_parameter_start,
                 $bond_parameter_step,
                 $bond_parameter_end ) =
                map { $bond_parameter_restraints->{$residue_name}
                                                  {$bond_parameter_name}{$_} }
                    ( 'from', 'step', 'to' );
            my ( $bond_parameter_type ) =
                detect_bond_parameter_type( $bond_parameter_name );
            my $bond_parameter_values = determine_bond_parameter_values(
                $parameters,
                $bond_parameter_name,
                $bond_parameter_start,
                $bond_parameter_step,
                $bond_parameter_end,
                { 'in_radians' => $in_radians }
            );
            $default_bond_parameters{$residue_name}{$bond_parameter_name} = {
                'from' => $bond_parameter_start,
                'step' => $bond_parameter_step,
                'to' => $bond_parameter_end,
                'values' => $bond_parameter_values,
                'type' => $bond_parameter_type,
                'units' => (
                    $bond_parameter_type eq 'bond_length' ?
                    'angstroms' :
                    ( $in_radians ? 'radians' : 'degrees' )
                )
            };
        }
    }

    if( ! %{ $bond_parameters } ) {
        for my $residue_name ( keys %default_bond_parameters ) {
            for my $bond_parameter_name (
                keys %{ $default_bond_parameters{$residue_name} } ) {
                $bond_parameters->{$residue_name}{$bond_parameter_name} =
                    $default_bond_parameters{$residue_name}{$bond_parameter_name};
            }
        }
    }

    my $reverse_dihedral_angle_name =
        $parameters->{'_[local]_reverse_dihedral_angle_name'};

    for my $residue_name ( keys %{ $bond_parameters } ) {
        my $residue_bond_parameters = $bond_parameters->{$residue_name};
        for my $bond_parameter_name ( keys %{ $residue_bond_parameters } ) {
            my ( $bond_parameter_type ) =
                detect_bond_parameter_type( $bond_parameter_name );

            # Any residue name has to be also checked.
            my @name_parts = split /(-|\.)/, $bond_parameter_name;
            foreach( uniq ( $residue_name, '*' ) ) {
                next if scalar @name_parts > 1;
                next if ! exists $reverse_dihedral_angle_name->{$_};
                next if ! exists $reverse_dihedral_angle_name->{$_}{$bond_parameter_name};

                @name_parts =
                    split /(-|\.)/,
                    $reverse_dihedral_angle_name->{$_}{$bond_parameter_name};

                last;
            }

            my $alt_bond_parameter_names =
                alt_bond_parameter_names( join( '', @name_parts ) );

            my $stop_early = 0;
            foreach( uniq ( $residue_name, '*' ) ) {
                for my $alt_bond_parameter_name (
                    uniq( $bond_parameter_name, @{ $alt_bond_parameter_names } ) ) {
                    for my $parameter_key ( 'from', 'step', 'to' ) {
                        next if ! (
                            exists $bond_parameters->{$residue_name} &&
                            exists $bond_parameters->{$residue_name}{$bond_parameter_name} &&
                            exists $bond_parameters->{$residue_name}{$bond_parameter_name}{$parameter_key} &&
                            $bond_parameters->{$residue_name}{$bond_parameter_name}{$parameter_key} eq '*'
                        );

                        if( exists $bond_parameters->{$_} &&
                            exists $bond_parameters->{$_}{$alt_bond_parameter_name} &&
                            exists $bond_parameters->{$_}{$alt_bond_parameter_name}{$parameter_key} &&
                            $bond_parameters->{$_}{$alt_bond_parameter_name}{$parameter_key} ne '*' ) {
                            $bond_parameters->{$residue_name}{$bond_parameter_name}{$parameter_key} =
                                $bond_parameters->{$_}{$alt_bond_parameter_name}{$parameter_key};
                            next;
                        }

                        if( exists $default_bond_parameters{$_} &&
                            exists $default_bond_parameters{$_}{$alt_bond_parameter_name} &&
                            exists $default_bond_parameters{$_}{$alt_bond_parameter_name}{$parameter_key} &&
                            $default_bond_parameters{$_}{$alt_bond_parameter_name}{$parameter_key} ne '*' ) {
                            $bond_parameters->{$residue_name}{$bond_parameter_name}{$parameter_key} =
                                $default_bond_parameters{$_}{$alt_bond_parameter_name}{$parameter_key};
                            next;
                        }
                    }

                    if( exists $bond_parameters->{$_} &&
                        exists $bond_parameters->{$_}{'from'} &&
                        exists $bond_parameters->{$_}{'step'} &&
                        exists $bond_parameters->{$_}{'to'} &&
                        $bond_parameters->{$_}{'from'} ne '*' &&
                        $bond_parameters->{$_}{'step'} ne '*' &&
                        $bond_parameters->{$_}{'to'} ne '*' ) {
                        $stop_early = 1;
                        last;
                    }
                }

                last if $stop_early;
            }
        }
    }

    return;
}

#
# Creates and returns random number in the defined range.
# Input:
#     $ranges - array of range starts and ends;
#     $count - count of required numbers;
# Output:
#     @sequence - sequence of random numbers.
#

sub random_sequence
{
    my ( $ranges, $count, $rand_seed ) = @_;
    if( defined $rand_seed ) {
        srand( $rand_seed );
    }
    my @sequence = ();
    foreach( 0..$count-1 ) {
        my @values = ();
        for my $range ( @{ $ranges } ) {
            push @values, $range->[0] + rand() * ( $range->[1] - $range->[0] );
        }
        push @sequence, \@values;
    }
    return \@sequence;
}

#
# Creates and returns Halton sequence element of defined index and base.
# Input:
#     $b - base;
#     $i - index;
# Output:
#     $r - sequence element.
#

sub halton_element
{
    my ( $b, $i ) = @_;
    my $r = 0;
    my $f = 1 / $b;
    while( $i > 0 ) {
        $r += $f * ( $i % $b );
        $i = int( $i / $b );
        $f /= $b;
    }
    return $r;
}

#
# Creates and returns Halton sequence in the defined range.
# Input:
#     $ranges - array of range starts and ends;
#     $count - count of required numbers;
# Output:
#     @sequence - sequence of random numbers.
#

sub halton_sequence
{
    my ( $ranges, $count ) = @_;
    # HACK: for now 100 parameters should be enough.
    my $dim = scalar @{ $ranges };
    my $bases = primes( 0, 100 );
    my @sequence = ();
    for my $i ( 0..$count-1 ) {
        my @point = ();
        foreach( 0..$dim-1 ) {
            push @point,
                $ranges->[$_][0] +
                halton_element( $bases->[$_], $i ) *
                ( $ranges->[$_][1] - $ranges->[$_][0] );
        }
        push @sequence, \@point;
    }
    return \@sequence;
}

1;
