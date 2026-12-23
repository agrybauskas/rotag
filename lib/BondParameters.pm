package BondParameters;

use strict;
use warnings;

use Exporter qw( import );
our @EXPORT_OK = qw( alt_bond_parameter_names
                     bendable_angles
                     combine_bond_and_energy
                     collect_bond_angles
                     collect_bond_lengths
                     collect_bond_parameters
                     collect_dihedral_angles
                     combine_bond_parameters
                     default_bond_parameter_values
                     detect_bond_parameter_type
                     filter_bond_parameters
                     rotatable_bonds
                     score_bond_parameter_name
                     stretchable_bonds );

use Carp;
use Clone qw( clone );
use List::Util qw( any
                   shuffle
                   uniq );

use BondPath;
use AtomProperties qw( contains_hetatoms
                       contains_sidechain_atoms );
use ConnectAtoms qw( is_neighbour );
use Combinatorics qw( permutation );
use Measure qw( bond_angle
                bond_length
                dihedral_angle );
use PDBxParser qw( expand
                   filter_new
                   follow_hetatoms
                   split_by
                   unique_residue_key );

#
# Identifies bonds that can be rotated by torsional angle.
# Input:
#     $parameters - parameter data structure (see Parameters.pm);
#     $atom_site - atom site data structure (see PDBxParser.pm);
#     $options->{'start_atom_ids'} - starting atom ids;
#     $options->{'include_mainchain'} - flag that includes main-chain atoms;
#     $options->{'include_hetatoms'} - flag that includes heteroatoms.
# Output:
#     adds data structure that describes rotatable bonds and the constituent atom
#     ids of the bond.
#

sub rotatable_bonds
{
    my ( $parameters, $atom_site, $options ) = @_;
    my ( $start_atom_ids, $start_atom_names, $include_mainchain,
         $include_hetatoms, $ignore_connections ) = (
        $options->{'start_atom_ids'},
        $options->{'start_atom_names'},
        $options->{'include_mainchain'},
        $options->{'include_hetatoms'},
        $options->{'ignore_connections'}
    );

    $include_mainchain //= 0;
    $include_hetatoms //= 0;
    $ignore_connections //= {
        'label_atom_id' => {
            'N' => { 'CD' => 1 },
        },
    };

    my $explicit_dihedral_names = $parameters->{'_[local]_dihedral_angle_name'};

    my $residue_groups =
        split_by( { 'atom_site' => $atom_site, 'append_dot' => 1 } );

    my %rotatable_bonds = ();
    my %bond_order = ();
    my $bond_order_idx = 1;

    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        my $residue_site =
            filter_new( $atom_site,
                        { 'include' =>
                          { 'id' => $residue_groups->{$residue_unique_key}
                                                     {'atom_ids'} } } );

        if( $include_mainchain ) {
            my @expanded_atom_ids = @{ expand( $residue_site, $atom_site, 1, 1)};
            my ( $residue_id, $chain_id, $pdbx_model_id, $alt_id ) =
                split ',', $residue_unique_key;
            $start_atom_ids =
                filter_new( $residue_site,
                            { 'include' => { 'id' => \@expanded_atom_ids,
                                             'label_atom_id' => [ 'C' ],
                                             'label_asym_id' => [ $chain_id ],
                                             'pdbx_PDB_model_num' => [ $pdbx_model_id ],
                                             'label_alt_id' => [ $alt_id ] },
                              'exclude' => { 'label_seq_id' => [ $residue_id ] },
                              'return_data' => 'id' } );
            $start_atom_ids = @{ $start_atom_ids } ? $start_atom_ids : undef;
        }

        if( $include_hetatoms ) {
            my @expanded_atom_ids =
                @{ follow_hetatoms( $residue_site, $atom_site ) };
            $residue_site = {
                %{ $residue_site },
                %{ filter_new( $atom_site,
                               { 'include' => { 'id' => \@expanded_atom_ids,
                                                'group_PDB' => [ 'HETATM' ] } } ) }
            };
        }

        my $bond_paths = BondPath->new( {
            'atom_site' => $residue_site,
            'start_atom_ids' => $start_atom_ids,
            'start_atom_names' => $start_atom_names,
            'include_hetatoms' => $include_hetatoms,
            'ignore_connections' => $ignore_connections,
        } );

        my %rotatable_bonds_cache = ();
        for my $fourth_atom_id ( @{ $bond_paths->get_atom_order } ) {
            my $third_atom_id = $bond_paths->get_atom_id_to( $fourth_atom_id );

            next if ! defined $third_atom_id;

            my $second_atom_id = $bond_paths->get_atom_id_to( $third_atom_id );

            next if ! defined $second_atom_id;

            my $first_atom_id = $bond_paths->get_atom_id_to( $second_atom_id );

            next if ! defined $first_atom_id;

            # Checks for mainchains and heteroatoms.
            next if ! $include_mainchain &&
                ! contains_sidechain_atoms( $parameters,
                                            $atom_site,
                                            [ $first_atom_id, $second_atom_id,
                                              $third_atom_id, $fourth_atom_id ] ) &&
                ! contains_hetatoms( $atom_site,
                                     [ $first_atom_id, $second_atom_id,
                                       $third_atom_id, $fourth_atom_id ] );

            # In order not to get unnecessary bond parameters, there should be
            # no bond parameters that contains pseudo connections, but do not
            # contain heteroatoms.
            next if ! contains_hetatoms( $atom_site,
                                         [ $first_atom_id, $second_atom_id,
                                           $third_atom_id, $fourth_atom_id ] ) &&
                any { $bond_paths->get_connection_type( $_->[0], $_->[1] ) eq 'connections_hetatom' }
                     ( [ $first_atom_id, $second_atom_id ],
                       [ $second_atom_id, $third_atom_id ],
                       [ $third_atom_id, $fourth_atom_id ] );

            # Check on hybridization.
            if( ! exists $atom_site->{$second_atom_id}{'hybridization'} ) {
                confess "atom with id $second_atom_id lacks information about " .
                    "hybridization";
            }
            if( ! exists $atom_site->{$third_atom_id}{'hybridization'} ){
                confess "atom with id $third_atom_id lacks information " .
                    "about hybridization";
            }

            # If one of the bond atoms are sp3, it is rotatable.
            if( $atom_site->{$second_atom_id}{'hybridization'} eq 'sp3' ||
                $atom_site->{$third_atom_id}{'hybridization'} eq 'sp3' ||
                ( $include_hetatoms &&
                  $atom_site->{$fourth_atom_id}{'group_PDB'} eq 'HETATM' ) ) {
                if( exists $rotatable_bonds_cache{$second_atom_id}{$third_atom_id} &&
                    ! ( $include_hetatoms &&
                        $bond_paths->get_connection_type( $third_atom_id,
                                                          $fourth_atom_id ) eq 'connections_hetatom' ) ) {
                    push @{ $rotatable_bonds{$fourth_atom_id} },
                        $rotatable_bonds_cache{$second_atom_id}{$third_atom_id};
                } else {
                    push @{ $rotatable_bonds{$fourth_atom_id} },
                        [ $first_atom_id, $second_atom_id, $third_atom_id,
                          $fourth_atom_id ];
                    $rotatable_bonds_cache{$second_atom_id}{$third_atom_id} =
                        [ $first_atom_id, $second_atom_id, $third_atom_id,
                          $fourth_atom_id ];
                }
            }

            # If bond atoms are sp2/sp (do not rotate) or just is a continuation
            # of the bond chain, inherits its previous atom's rotatable bonds.
            if( exists $rotatable_bonds{$third_atom_id} ) {
                unshift @{ $rotatable_bonds{$fourth_atom_id} },
                    grep { scalar( grep { defined $residue_site->{$_} } @{ $_ } ) == 4 }
                        @{ $rotatable_bonds{$third_atom_id} };
            }

            $bond_order{$second_atom_id}{$third_atom_id} = $bond_order_idx;
            $bond_order_idx++;
        }
    }

    # Naming the rotatable bonds and calculating their values.
    my %dihedral_angles_cache = ();
    for my $atom_id ( keys %rotatable_bonds ) {
        my $residue_name = $atom_site->{$atom_id}{'label_comp_id'};
        for my $bond_atom_ids ( @{ $rotatable_bonds{$atom_id} } ) {
            my @rotatable_bond_name_keys =
                ( bond_parameter_name_key(
                      $atom_site,
                      $bond_atom_ids ),
                  bond_parameter_name_key(
                      $atom_site,
                      $bond_atom_ids,
                      { 'add_any_trailing_atoms' => 1 } ) );
            my ( $rotatable_bond_name ) =
                grep { defined $_ }
                     ( ( map { $explicit_dihedral_names->{$residue_name}{$_} }
                             @rotatable_bond_name_keys ),
                       ( map { $explicit_dihedral_names->{'*'}{$_} }
                             @rotatable_bond_name_keys ),
                       $rotatable_bond_name_keys[0] );

            my $alt_rotatable_bond_name = $rotatable_bond_name;
            $alt_rotatable_bond_name =~ s/\{[A-Za-z0-9]*\}//g;

            # Calculates dihedral angle if it is not already calculated.
            my $dihedral_angle_key = join ",", @{ $bond_atom_ids };
            if( ! defined $dihedral_angles_cache{$dihedral_angle_key} ) {
                $dihedral_angles_cache{$dihedral_angle_key} = dihedral_angle(
                    [ map { [ $atom_site->{$_}{'Cartn_x'},
                              $atom_site->{$_}{'Cartn_y'},
                              $atom_site->{$_}{'Cartn_z'} ] }
                         @{ $bond_atom_ids } ]
                    );
            }

            $atom_site->{$atom_id}{'rotatable_bonds'}{$rotatable_bond_name} = {
                'order' => $bond_order{$bond_atom_ids->[1]}{$bond_atom_ids->[2]},
                'rank' => 1,
                'atom_ids' => $bond_atom_ids,
                'origin_atom_ids_key' =>
                    join( ',', map { $_ ne '.' &&
                                     defined $atom_site->{$_}{'origin_atom_id'} ?
                                     $atom_site->{$_}{'origin_atom_id'} : $_ }
                               map { defined $_ ? $_ : '.'  }
                               map { $bond_atom_ids->[$_] } 0..3 ),
                'value' => $dihedral_angles_cache{$dihedral_angle_key},
                'alt_name' => $alt_rotatable_bond_name
            };
        }
    }

    return;
}

#
# Identifies bonds that can be stretched.
# Input:
#     $parameters - parameter data structure (see Parameters.pm);
#     $atom_site - atom site data structure (see PDBxParser.pm);
#     $options->{'start_atom_ids'} - starting atom ids;
#     $options->{'include_mainchain'} - flag that includes main-chain atoms;
#     $options->{'include_hetatoms'} - flag that includes heteroatoms.
# Output:
#     adds data structure that describes stretchable bonds and the constituent
#     atom ids of the bond.
#

sub stretchable_bonds
{
    my ( $parameters, $atom_site, $options  ) = @_;
    my ( $start_atom_ids, $start_atom_names, $include_mainchain,
         $include_hetatoms ) = (
        $options->{'start_atom_ids'},
        $options->{'start_atom_names'},
        $options->{'include_mainchain'},
        $options->{'include_hetatoms'}
    );

    $include_mainchain //= 0;
    $include_hetatoms //= 0;

    my $residue_groups =
        split_by( { 'atom_site' => $atom_site, 'append_dot' => 1 } );

    my %stretchable_bonds = ();
    my %bond_order = ();
    my $bond_order_idx = 1;

    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        my $residue_site =
            filter_new( $atom_site,
                        { 'include' =>
                          { 'id' => $residue_groups->{$residue_unique_key}
                                                     {'atom_ids'} } } );

        if( $include_mainchain ) {
            my @expanded_atom_ids = @{ expand( $residue_site, $atom_site, 1 ) };
            my ( $residue_id, $chain_id, $pdbx_model_id, $alt_id ) =
                split ',', $residue_unique_key;
            $start_atom_ids =
                filter_new( $residue_site,
                            { 'include' => { 'id' => \@expanded_atom_ids,
                                             'label_atom_id' => [ 'C' ],
                                             'label_asym_id' => [ $chain_id ],
                                             'pdbx_PDB_model_num' => [ $pdbx_model_id ],
                                             'label_alt_id' => [ $alt_id ] },
                              'exclude' => { 'label_seq_id' => [ $residue_id ] },
                              'return_data' => 'id' } );
            $start_atom_ids = @{ $start_atom_ids } ? $start_atom_ids : undef;
        }

        if( $include_hetatoms ) {
            my @expanded_atom_ids =
                @{ follow_hetatoms( $residue_site, $atom_site ) };
            $residue_site = {
                %{ $residue_site },
                %{ filter_new( $atom_site,
                               { 'include' => { 'id' => \@expanded_atom_ids,
                                                'group_PDB' => [ 'HETATM' ] } } ) }
            };
        }

        my $bond_paths = BondPath->new( {
            'atom_site' => $residue_site,
            'start_atom_ids' => $start_atom_ids,
            'start_atom_names' => $start_atom_names,
            'include_hetatoms' => $include_hetatoms,
        } );

        for my $second_atom_id ( @{ $bond_paths->get_atom_order } ) {
            my $first_atom_id = $bond_paths->get_atom_id_to( $second_atom_id );

            next if ! defined $first_atom_id;

            # Checks for mainchains and heteroatoms.
            next if ! $include_mainchain &&
                ! contains_sidechain_atoms( $parameters,
                                            $atom_site,
                                            [ $first_atom_id, $second_atom_id ] ) &&
                ! contains_hetatoms( $atom_site,
                                     [ $first_atom_id, $second_atom_id ] );

            push @{ $stretchable_bonds{$second_atom_id} },
                [ $first_atom_id, $second_atom_id ];

            # Adds bond if it is a continuation of identified bonds.
            if( exists $stretchable_bonds{$first_atom_id} ) {
                unshift @{ $stretchable_bonds{$second_atom_id} },
                    grep { scalar( grep { defined $residue_site->{$_} } @{ $_ } ) == 2 }
                        @{ $stretchable_bonds{$first_atom_id} };
            }

            $bond_order{$first_atom_id}{$second_atom_id} = $bond_order_idx;
            $bond_order_idx++;
        }
    }

    # Naming the stretchable bonds and calculating their values.
    my %bond_lengths_cache = ();
    for my $atom_id ( keys %stretchable_bonds ) {
        for my $bond_atom_ids ( @{ $stretchable_bonds{$atom_id} } ) {
            my ( $stretchable_bond_name ) =
                ( bond_parameter_name_key( $atom_site,
                                           $bond_atom_ids ) );

            my $alt_stretchable_bond_name = $stretchable_bond_name;
            $alt_stretchable_bond_name =~ s/\{[A-Za-z0-9]*\}//g;

            # Calculates bond length if it is not already calculated.
            my $bond_length_key = join ",", @{ $bond_atom_ids };
            if( ! defined $bond_lengths_cache{$bond_length_key} ) {
                $bond_lengths_cache{$bond_length_key} = bond_length(
                    [ map { [ $atom_site->{$_}{'Cartn_x'},
                              $atom_site->{$_}{'Cartn_y'},
                              $atom_site->{$_}{'Cartn_z'} ] }
                         @{ $bond_atom_ids } ]
                );
            }

            $atom_site->{$atom_id}{'stretchable_bonds'}{$stretchable_bond_name} = {
                'order' => $bond_order{$bond_atom_ids->[0]}{$bond_atom_ids->[1]},
                'rank' => 3,
                'atom_ids' => $bond_atom_ids,
                'origin_atom_ids_key' =>
                    join( ',', map { $_ ne '.' &&
                                     defined $atom_site->{$_}{'origin_atom_id'} ?
                                     $atom_site->{$_}{'origin_atom_id'} : $_ }
                               map { defined $_ ? $_ : '.'  }
                               map { $bond_atom_ids->[$_] } 0..3 ),
                'value' => $bond_lengths_cache{$bond_length_key},
                'alt_name' => $alt_stretchable_bond_name
            };
        }
    }

    return;
}

#
# Identifies bonds that can be bended.
# Input:
#     $parameters - parameter data structure (see Parameters.pm);
#     $atom_site - atom site data structure (see PDBxParser.pm);
#     $options->{'start_atom_ids'} - starting atom ids;
#     $options->{'include_mainchain'} - flag that includes main-chain atoms;
#     $options->{'include_hetatoms'} - flag that includes heteroatoms.
# Output:
#     adds data structure that describes bendable bonds and the constituent atom
#     ids of the bond.
#

sub bendable_angles
{
    my ( $parameters, $atom_site, $options ) = @_;
    my ( $start_atom_ids, $start_atom_names, $include_mainchain,
         $include_hetatoms ) = (
        $options->{'start_atom_ids'},
        $options->{'start_atom_names'},
        $options->{'include_mainchain'},
        $options->{'include_hetatoms'}
    );

    $include_mainchain //= 0;
    $include_hetatoms //= 0;

    my $residue_groups =
        split_by( { 'atom_site' => $atom_site, 'append_dot' => 1 } );

    my %bendable_angles = ();
    my %bond_order = ();
    my $bond_order_idx = 1;

    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        my $residue_site =
            filter_new( $atom_site,
                        { 'include' =>
                          { 'id' => $residue_groups->{$residue_unique_key}
                                                     {'atom_ids'} } } );

        if( $include_mainchain ) {
            my @expanded_atom_ids = @{ expand( $residue_site, $atom_site, 1 ) };
            my ( $residue_id, $chain_id, $pdbx_model_id, $alt_id ) =
                split ',', $residue_unique_key;
            $start_atom_ids =
                filter_new( $residue_site,
                            { 'include' => { 'id' => \@expanded_atom_ids,
                                             'label_atom_id' => [ 'C' ],
                                             'label_asym_id' => [ $chain_id ],
                                             'pdbx_PDB_model_num' => [ $pdbx_model_id ],
                                             'label_alt_id' => [ $alt_id ] },
                              'exclude' => { 'label_seq_id' => [ $residue_id ] },
                              'return_data' => 'id' } );
            $start_atom_ids = @{ $start_atom_ids } ? $start_atom_ids : undef;
        }

        if( $include_hetatoms ) {
            my @expanded_atom_ids =
                @{ follow_hetatoms( $residue_site, $atom_site ) };
            $residue_site = {
                %{ $residue_site },
                %{ filter_new( $atom_site,
                               { 'include' => { 'id' => \@expanded_atom_ids,
                                                'group_PDB' => [ 'HETATM' ] } } ) }
            };
        }

        my $bond_paths = BondPath->new( {
            'atom_site' => $residue_site,
            'start_atom_ids' => $start_atom_ids,
            'start_atom_names' => $start_atom_names,
            'include_hetatoms' => $include_hetatoms,
        } );

        for my $third_atom_id ( @{ $bond_paths->get_atom_order } ) {
            my $second_atom_id = $bond_paths->get_atom_id_to( $third_atom_id );

            next if ! defined $second_atom_id;

            my $first_atom_id = $bond_paths->get_atom_id_to( $second_atom_id );

            next if ! defined $first_atom_id;

            # Checks for mainchains and heteroatoms.
            next if ! $include_mainchain &&
                ! contains_sidechain_atoms( $parameters,
                                            $atom_site,
                                            [ $first_atom_id, $second_atom_id,
                                              $third_atom_id ] ) &&
                ! contains_hetatoms( $atom_site,
                                     [ $first_atom_id, $second_atom_id,
                                       $third_atom_id ] );

            push @{ $bendable_angles{$third_atom_id} },
                [ $first_atom_id, $second_atom_id, $third_atom_id ];

            # Adds bond if it is a continuation of identified bonds.
            if( exists $bendable_angles{$second_atom_id} ) {
                unshift @{ $bendable_angles{$third_atom_id} },
                    grep { scalar( grep { defined $residue_site->{$_} } @{ $_ } ) == 3 }
                        @{ $bendable_angles{$second_atom_id} };
            }

            $bond_order{$first_atom_id}{$second_atom_id}{$third_atom_id} = $bond_order_idx;
            $bond_order_idx++;
        }
    }

    # Naming the bendable angles and calculating their values.
    my %bond_angles_cache = ();
    for my $atom_id ( keys %bendable_angles ) {
        for my $bond_atom_ids ( @{ $bendable_angles{$atom_id} } ) {
            my ( $bendable_angle_name ) =
                ( bond_parameter_name_key( $atom_site,
                                           $bond_atom_ids ) );

            my $alt_bendable_angle_name = $bendable_angle_name;
            $alt_bendable_angle_name =~ s/\{[A-Za-z0-9]*\}//g;

            # Calculates bond angle if it is not already calculated.
            my $bond_angle_key = join ",", @{ $bond_atom_ids };
            if( ! defined $bond_angles_cache{$bond_angle_key} ) {
                $bond_angles_cache{$bond_angle_key} = bond_angle(
                    [ map { [ $atom_site->{$_}{'Cartn_x'},
                              $atom_site->{$_}{'Cartn_y'},
                              $atom_site->{$_}{'Cartn_z'} ] }
                         @{ $bond_atom_ids } ]
                );
            }

            $atom_site->{$atom_id}{'bendable_angles'}{$bendable_angle_name} = {
                'order' => $bond_order{$bond_atom_ids->[0]}
                                      {$bond_atom_ids->[1]}
                                      {$bond_atom_ids->[2]},
                'rank' => 2,
                'atom_ids' => $bond_atom_ids,
                'origin_atom_ids_key' =>
                    join( ',', map { $_ ne '.' &&
                                     defined $atom_site->{$_}{'origin_atom_id'} ?
                                     $atom_site->{$_}{'origin_atom_id'} : $_ }
                               map { defined $_ ? $_ : '.'  }
                               map { $bond_atom_ids->[$_] } 0..3 ),
                'value' => $bond_angles_cache{$bond_angle_key},
                'alt_name' => $alt_bendable_angle_name
            };
        }
    }

    return;
}

#
# Collects dihedral angles for all given atoms that are described in atom site
# data structure (produced by obtain_atom_site or functions that uses it).
# Input:
#     $atom_site - atom site data structure (see PDBxParser.pm).
#     'rotatable_bonds' value must be present that is generated with
#     rotatable_bonds().
# Output:
#     %dihedral_angles - returns non-redundant dihedral angles.

sub collect_dihedral_angles
{
    my ( $atom_site, $options ) = @_;
    my ( $ignore_dihedral_angles ) = ( $options->{'ignore_dihedral_angles'} );

    $ignore_dihedral_angles //= {
        'N-CA-C-O' => 1,
    };

    my $residue_groups =
        split_by( { 'atom_site' => $atom_site, 'append_dot' => 1 } );

    my %dihedral_angles = ();
    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        my $unique_rotatable_bonds = unique_bond_parameters(
            { map { ( $_ => $atom_site->{$_}{'rotatable_bonds'} ) }
              grep { defined $atom_site->{$_}{'rotatable_bonds'} }
                  @{ $residue_groups->{$residue_unique_key}{'atom_ids'} } }
        );
        $dihedral_angles{$residue_unique_key} = {
            map { ( $_ => $unique_rotatable_bonds->{$_} ) }
            grep { ! ( defined $ignore_dihedral_angles->{$_} &&
                       $ignore_dihedral_angles->{$_} ) }
            keys %{ $unique_rotatable_bonds }
        };
    }

    return \%dihedral_angles;
}

#
# Collects bond lengths for all given atoms that are described in atom site
# data structure (produced by obtain_atom_site or functions that uses it).
# Input:
#     $atom_site - atom site data structure (see PDBxParser.pm).
#     'stretchable_bonds' value must be present that is generated with
#     stretchable_bonds().
# Output:
#     %bond_lengths - returns non-redundant bond lengths.

sub collect_bond_lengths
{
    my ( $atom_site ) = @_;

    my $residue_groups =
        split_by( { 'atom_site' => $atom_site, 'append_dot' => 1 } );

    my %bond_lengths = ();
    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        my $unique_stretchable_bonds = unique_bond_parameters(
            { map { ( $_ => $atom_site->{$_}{'stretchable_bonds'} ) }
              grep { defined $atom_site->{$_}{'stretchable_bonds'} }
                  @{ $residue_groups->{$residue_unique_key}{'atom_ids'} } }
        );
        $bond_lengths{$residue_unique_key} = $unique_stretchable_bonds;
    }

    return \%bond_lengths;
}

#
# Collects bond angles for all given atoms that are described in atom site
# data structure (produced by obtain_atom_site or functions that uses it).
# Input:
#     $atom_site - atom site data structure (see PDBxParser.pm).
#     'bendable_angles' value must be present that is generated with
#     bendable_angles().
# Output:
#     %bond_angles - returns non-redundant bond angles.

sub collect_bond_angles
{
    my ( $atom_site ) = @_;

    my $residue_groups =
        split_by( { 'atom_site' => $atom_site, 'append_dot' => 1 } );

    my %bond_angles = ();
    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        my $unique_bendable_angles = unique_bond_parameters(
            { map { ( $_ => $atom_site->{$_}{'bendable_angles'} ) }
              grep { defined $atom_site->{$_}{'bendable_angles'} }
                  @{ $residue_groups->{$residue_unique_key}{'atom_ids'} } }
        );
        $bond_angles{$residue_unique_key} = $unique_bendable_angles;
    }

    return \%bond_angles;
}

#
# Collects bond parameters for all given atoms that are described in atom site
# data structure (produced by obtain_atom_site or functions that uses it).
# Input:
#     $atom_site - atom site data structure (see PDBxParser.pm).
#     'rotatable_bonds', 'bendable_angles' or 'stretchable_bonds' values must be
#     present.
# Output:
#     %bond_parameters - returns non-redundant bond parameters.

sub collect_bond_parameters
{
    my ( $atom_site, $atom_id ) = @_;

    my %atom_site =
        ( defined $atom_id && exists $atom_site->{$atom_id} ?
          ( $atom_id => $atom_site->{$atom_id} ) :
          ( %{ clone $atom_site } ) );

    my $dihedral_angles = collect_dihedral_angles( \%atom_site );
    my $bendable_angles = collect_bond_angles( \%atom_site );
    my $stretchable_bonds = collect_bond_lengths( \%atom_site );

    my $residue_groups =
        split_by( { 'atom_site' => \%atom_site, 'append_dot' => 1 } );

    my %bond_parameters = ();
    for my $residue_unique_key ( sort keys %{ $residue_groups } ) {
        $bond_parameters{$residue_unique_key} = {
            ( defined $dihedral_angles->{$residue_unique_key} ?
              %{ $dihedral_angles->{$residue_unique_key} } : () ),
            ( defined $bendable_angles->{$residue_unique_key} ?
              %{ $bendable_angles->{$residue_unique_key} } : () ),
            ( defined $stretchable_bonds->{$residue_unique_key} ?
              %{ $stretchable_bonds->{$residue_unique_key} } : () ),
        };
    }

    return \%bond_parameters;
}

#
# Reduces bond parameters to non-redundant ones.
# Input:
#     $bond_parameters - bond parameter data structure produced by
#     rotatable_bonds(), stretchable_bonds() or bendable_angles().
# Output:
#     %unique_bond_parameters - unique bond parameter values.

sub unique_bond_parameters
{
    my ( $bond_parameters ) = @_;
    my %unique_bond_parameters;
    for my $atom_id ( sort keys %{ $bond_parameters } ) {
        for my $parameter_name ( keys %{ $bond_parameters->{"$atom_id"} } ) {
            if( ! exists $unique_bond_parameters{"$parameter_name"} ) {
                $unique_bond_parameters{"$parameter_name"} =
                    $bond_parameters->{"$atom_id"}{"$parameter_name"};
            } else {
                # Sometimes there might be bond parameter namespace clashes so,
                # the bond parameters with highest order are used.
                $unique_bond_parameters{"$parameter_name"} =
                    $bond_parameters->{"$atom_id"}{"$parameter_name"}{'order'} >
                    $unique_bond_parameters{"$parameter_name"}{'order'} ||
                    $bond_parameters->{"$atom_id"}{"$parameter_name"}{'rank'} <
                    $unique_bond_parameters{"$parameter_name"}{'rank'} ?
                    $bond_parameters->{"$atom_id"}{"$parameter_name"} :
                    $unique_bond_parameters{"$parameter_name"};
            }
        }
    }
    return \%unique_bond_parameters;
}

sub combine_bond_parameters
{
    my ( $bond_parameters ) = @_;
    my %combined_bond_parameters = ();
    for my $bond_parameter ( @{ $bond_parameters } ) {
        for my $parameter_name ( keys %{ $bond_parameter } ) {
            next if exists $combined_bond_parameters{$parameter_name};

            $combined_bond_parameters{$parameter_name} =
                $bond_parameter->{$parameter_name};
        }
    }
    return \%combined_bond_parameters;
}

sub filter_bond_parameters
{
    my ( $parameters, $atom_site, $bond_parameters,
         $bond_parameters_filtered_by, $residue_name ) = @_;

    my @residue_names = ();
    if( defined $residue_name ) {
        @residue_names = ( $residue_name );
    } else {
        @residue_names =
            sort { $a cmp $b }
            uniq
            map { $atom_site->{$_}{'label_comp_id'} }
            keys %{ $atom_site };
    }

    my %bond_parameters_in_residue = ();
    for my $resname ( @residue_names ) {
        if( defined $bond_parameters_filtered_by->{$resname} ) {
            %bond_parameters_in_residue =
                ( %bond_parameters_in_residue,
                  %{ $bond_parameters_filtered_by->{$resname} } );
        } elsif( defined $bond_parameters_filtered_by->{'*'} ) {
            %bond_parameters_in_residue =
                ( %bond_parameters_in_residue,
                  %{ $bond_parameters_filtered_by->{'*'} } );
        }
    }

    my %filtered_bond_parameters = ();
    for my $bond_parameter_name ( keys %{ $bond_parameters } ) {
        my ( $bond_parameter_type, $contains_hetatom ) =
            detect_bond_parameter_type( $bond_parameter_name );
        my $alt_bond_parameter_names =
            alt_bond_parameter_names( $bond_parameter_name );

        next if $contains_hetatom &&
            ! any { exists $bond_parameters_in_residue{$_} }
                 @{ $alt_bond_parameter_names };
        next if ( $bond_parameter_type eq 'bond_length' ||
                  $bond_parameter_type eq 'bond_angle' ) &&
            ! any { exists $bond_parameters_in_residue{$_} }
                 @{ $alt_bond_parameter_names };

        next if ! any { exists $atom_site->{$_} }
                     @{ $bond_parameters->{$bond_parameter_name}{'atom_ids'} };

        $filtered_bond_parameters{$bond_parameter_name} =
            $bond_parameters->{$bond_parameter_name};
    }

    return \%filtered_bond_parameters;
}

# TODO: should be refactored.
sub detect_bond_parameter_type
{
    my ( $bond_parameter_name ) = @_;

    my @bond_parameter_name_parts = split /-|\./, $bond_parameter_name;

    my $bond_parameter_type;
    my $bond_parameter_default;
    if( scalar @bond_parameter_name_parts == 3 ) {
        $bond_parameter_type = 'bond_angle';
        $bond_parameter_default = '*-*-*';
    } elsif( scalar @bond_parameter_name_parts == 2 ) {
        $bond_parameter_type = 'bond_length';
        $bond_parameter_default = '*-*';
    } else {
        $bond_parameter_type = 'dihedral_angle';
        $bond_parameter_default = '*-*-*-*';
    }

    my $contains_hetatom = ( $bond_parameter_name =~ m/\./g ) ? 1 : 0;

    return $bond_parameter_type, $contains_hetatom, $bond_parameter_default;
}

sub bond_parameter_name_key
{
    my ( $atom_site, $bond_atom_ids, $options ) = @_;
    my ( $add_any_trailing_atoms ) = ( $options->{'add_any_trailing_atoms'} );
    $add_any_trailing_atoms //= 0;
    my @bond_parameter_name_key_parts = ();
    for my $i ( 0..$#{ $bond_atom_ids } ) {
        my $atom_symbol =
            $add_any_trailing_atoms && ( $i == 0 || $i == $#{ $bond_atom_ids })?
            '*' :
            $atom_site->{$bond_atom_ids->[$i]}{'label_atom_id'};
        my $ligand_site_id =
            $atom_site->{$bond_atom_ids->[$i]}{'ligand_site_id'};
        my $bond_symbol =
            $i == $#{ $bond_atom_ids } ?
            '':
            ( $atom_site->{$bond_atom_ids->[$i]}{'group_PDB'} eq 'HETATM' &&
              $atom_site->{$bond_atom_ids->[$i+1]}{'group_PDB'} eq 'ATOM' ) ||
            ( $atom_site->{$bond_atom_ids->[$i]}{'group_PDB'} eq 'ATOM' &&
              $atom_site->{$bond_atom_ids->[$i+1]}{'group_PDB'} eq 'HETATM' ) ||
            ( $atom_site->{$bond_atom_ids->[$i]}{'group_PDB'} eq 'HETATM' &&
              $atom_site->{$bond_atom_ids->[$i+1]}{'group_PDB'} eq 'HETATM' &&
              ! is_neighbour( $atom_site,
                              $bond_atom_ids->[$i],
                              $bond_atom_ids->[$i+1] ) ) ?
            '.' : '-';
        my $ligand_symbol = defined $ligand_site_id ? "{$ligand_site_id}": '';
        push @bond_parameter_name_key_parts,
            $atom_symbol, $ligand_symbol, $bond_symbol;
    }
    return join '', @bond_parameter_name_key_parts;
}

sub alt_bond_parameter_names
{
    my ( $bond_parameter_name ) = @_;

    $bond_parameter_name =~ s/\{[A-Za-z0-9]*\}//g;

    my $bond_name_parts = [ split( /(-|\.)/, $bond_parameter_name ) ];

    my @atom_name_parts =
        map { $bond_name_parts->[$_] }
        grep { $_ % 2 == 0 }
        ( 0..$#{ $bond_name_parts } );
    my @sep_name_parts =
        map { $bond_name_parts->[$_] }
        grep { $_ % 2 == 1 }
        ( 0..$#{ $bond_name_parts } );

    if( scalar @atom_name_parts == 1 ) {
        return [ $bond_parameter_name ];
    }

    my @sorted_bond_parameter_names = ();
    my $permutated_bond_parameter_parts = [];
    if( scalar @atom_name_parts == 4 ) {
        my @first_parts =
            $atom_name_parts[0] eq '*' ? ( '*' ) : ( $atom_name_parts[0], '*' );
        my @second_parts =
            $atom_name_parts[1] eq '*' ? ( '*' ) : ( $atom_name_parts[1], '*' );
        my @third_parts =
            $atom_name_parts[2] eq '*' ? ( '*' ) : ( $atom_name_parts[2], '*' );
        my @fourth_parts =
            $atom_name_parts[3] eq '*' ? ( '*' ) : ( $atom_name_parts[3], '*' );
        $permutated_bond_parameter_parts =
            permutation( 4, [], [ \@first_parts, \@second_parts,
                                  \@third_parts, \@fourth_parts ], [] );
    } elsif( scalar @atom_name_parts == 3 ) {
        my @first_parts =
            $atom_name_parts[0] eq '*' ? ( '*' ) : ( $atom_name_parts[0], '*' );
        my @second_parts =
            $atom_name_parts[1] eq '*' ? ( '*' ) : ( $atom_name_parts[1], '*' );
        my @third_parts =
            $atom_name_parts[2] eq '*' ? ( '*' ) : ( $atom_name_parts[2], '*' );
        $permutated_bond_parameter_parts =
            permutation( 3, [], [ \@first_parts, \@second_parts, \@third_parts ], [] );
    } elsif( scalar @atom_name_parts == 2 ) {
        my @first_parts =
            $atom_name_parts[0] eq '*' ? ( '*' ) : ( $atom_name_parts[0], '*' );
        my @second_parts =
            $atom_name_parts[1] eq '*' ? ( '*' ) : ( $atom_name_parts[1], '*' );
        $permutated_bond_parameter_parts =
            permutation( 2, [], [ \@first_parts, \@second_parts ], [] );
    }

    # For the bond parameter join, '-' is used as for now it does not matter if
    # the bond uses '-' or '.' separator for scoring function.
    my @sorted_permutated_bond_parameter_parts =
        sort { score_bond_parameter_name( join( '-', @{ $b } ) ) <=>
               score_bond_parameter_name( join( '-', @{ $a } ) ) }
            @{ $permutated_bond_parameter_parts };

    for my $permutated_bond_parameter_parts (
        @sorted_permutated_bond_parameter_parts ) {
        my @bond_parameter_parts = ();
        for my $i ( 0..$#{ $permutated_bond_parameter_parts } ) {
            push @bond_parameter_parts, $permutated_bond_parameter_parts->[$i];
            if( $i < $#{ $permutated_bond_parameter_parts } ) {
                push @bond_parameter_parts, $sep_name_parts[$i];
            }
        }
        push @sorted_bond_parameter_names, join( '', @bond_parameter_parts );
    }

    return \@sorted_bond_parameter_names;
}

sub score_bond_parameter_name
{
    my ( $bond_parameter_name ) = @_;
    my %positional_score = (
        0 => 1,
        1 => 2,
        2 => 4,
        3 => 8
    );
    my $score = 0;
    my @bond_name_parts = split /-|\./, $bond_parameter_name;
    for my $i ( 0..$#bond_name_parts ) {
        next if $bond_name_parts[$i] eq '*';
        $score += $positional_score{$i};
    }
    return $score;
}

sub combine_bond_and_energy
{
    my ( $parameters, $bond_parameters, $bond_energy ) = @_;
    my $pi = $parameters->{'_[local]_constants'}{'pi'};

    my $bond_parameter_groups =
        split_by( { 'atom_site' => $bond_parameters,
                    'attributes' => [ 'rotamer_id' ] }  );
    my %combined_parameters = ();
    for my $rotamer_id ( sort { $a <=> $b } keys %{ $bond_parameter_groups } ) {
        my $atom_ids = $bond_parameter_groups->{$rotamer_id}{'atom_ids'};
        my %visited_residue_keys = ();
        for my $atom_id ( @{ $atom_ids } ) {
            my $unique_residue_key =
                unique_residue_key( $bond_parameters->{$atom_id} );
            my $alt_unique_residue_key =
                unique_residue_key( $bond_parameters->{$atom_id},
                                    { 'pdbx_auth_alt_id' => '.' } );

            next if exists $visited_residue_keys{$unique_residue_key};
            next if exists $visited_residue_keys{$alt_unique_residue_key};

            $visited_residue_keys{$unique_residue_key} = 1;
            $visited_residue_keys{$alt_unique_residue_key} = 1;

            my @bond_parameter_names = ();
            my @bond_parameter_values = ();
            my $bond_parameter_ids =
                $bond_parameter_groups->{$rotamer_id}{'atom_ids'};
            for my $bond_parameter_id ( @{ $atom_ids } ) {
                my $bond_parameter_name =
                    $bond_parameters->{$bond_parameter_id}{'type'};
                my $bond_parameter_units =
                    $bond_parameters->{$bond_parameter_id}{'units'};
                my $bond_parameter_value =
                    $bond_parameters->{$bond_parameter_id}{'value'};

                my @site_ids =
                    map { $bond_parameters->{$bond_parameter_id}{$_} }
                    grep { exists $bond_parameters->{$bond_parameter_id}{$_} }
                        ( 'site_1_id', 'site_2_id', 'site_3_id', 'site_4_id' );

                my @bond_parameter_all_parts =
                    split /(-|\.)/, $bond_parameter_name;
                my @bond_parameter_parts =
                    map  { $bond_parameter_all_parts[$_] }
                    grep { $_ % 2 == 0 }
                         ( 0..$#bond_parameter_all_parts );
                my @bond_parameter_delimiters =
                    map  { $bond_parameter_all_parts[$_] }
                    grep { $_ % 2 > 0 }
                         ( 0..$#bond_parameter_all_parts );
                my @updated_bond_parameter_all_parts = ();
                for my $i ( 0..$#bond_parameter_parts ) {
                    my $site_id = $site_ids[$i];

                    if( defined $site_id && $site_id ne '.' ) {
                        push @updated_bond_parameter_all_parts,
                            $bond_parameter_parts[$i] . '{' . $site_id  . '}';
                    } else {
                        push @updated_bond_parameter_all_parts,
                            $bond_parameter_parts[$i];
                    }

                    if( $i < $#bond_parameter_parts ) {
                        push @updated_bond_parameter_all_parts,
                            $bond_parameter_delimiters[$i];
                    }
                }
                $bond_parameter_name =
                    join "", @updated_bond_parameter_all_parts;

                push @bond_parameter_names, $bond_parameter_name;

                if( $bond_parameter_units eq 'degrees' ) {
                    push @bond_parameter_values,
                        $pi * ( $bond_parameter_value / 180.0 );
                } else {
                    push @bond_parameter_values, $bond_parameter_value;
                }
            }

            next if ! @bond_parameter_names;

            my $parameter_comb = join ',', @bond_parameter_names;

            push @{ $combined_parameters{$unique_residue_key}
                                        {$parameter_comb}
                                        {'bond_combinations'} },
                [ @bond_parameter_values ];
            push @{ $combined_parameters{$unique_residue_key}
                                        {$parameter_comb}
                                        {'energy_combinations'} },
                [ ( exists $bond_energy->{$rotamer_id} &&
                    exists $bond_energy->{$rotamer_id}{'value'} ?
                    $bond_energy->{$rotamer_id}{'value'} : 0.0 ) ];

            # HACK: more robust approach than simple addition to the hash
            # should be found.
            next if $unique_residue_key eq $alt_unique_residue_key;

            push @{ $combined_parameters{$alt_unique_residue_key}
                                        {$parameter_comb}
                                        {'bond_combinations'} },
                [ @bond_parameter_values ];
            push @{ $combined_parameters{$alt_unique_residue_key}
                                        {$parameter_comb}
                                        {'energy_combinations'} },
                [ ( defined $bond_energy->{$rotamer_id}{'value'} ?
                    $bond_energy->{$rotamer_id}{'value'} : 0.0 ) ];
        }
    }

    return \%combined_parameters;
}

#
# Assign default bond parameter values.
# Input:
#     $parameters - general parameters (see Parameters.pm);
#     $bond_parameters - bond parameter data structure;
#     $residue_name - residue_name;
#     $bond_parameter_name - bond parameter name;
#     $options{'rand_seed'} - random seed;
#     $options{'rand_step'} - count of random parameter values;
# Output:
#     \@values - values of the bond parameters.
#

# TODO: needs to refactored.
sub default_bond_parameter_values
{
    my ( $parameters, $bond_parameters, $residue_name, $bond_parameter_name,
         $bond_parameter_count, $options ) = @_;
    my ( $rand_seed, $rand_step, $original_bond_parameters ) =
        ( $options->{'rand_seed'},
          $options->{'rand_step'},
          $options->{'original_bond_parameters'} );

    my $pi = $parameters->{'_[local]_constants'}{'pi'};

    my ( $bond_parameter_type ) =
        detect_bond_parameter_type( $bond_parameter_name );

    my $residue_and_bond_name_pairs = {
        'bond_length' => [
            # Both residue and parameter names are defined.
            [ $residue_name, $bond_parameter_name ],
            # Only bond parameter name is defined.
            [ '*', $bond_parameter_name ],
            # Only residue name is defined.
            [ $residue_name, '*-*' ],
            # Neither residue nor parameter names are defined.
            [ '*', '*-*' ],
        ],
        'bond_angle' => [
            # Both residue and parameter names are defined.
            [ $residue_name, $bond_parameter_name ],
            # Only bond parameter name is defined.
            [ '*', $bond_parameter_name ],
            # Only residue name is defined.
            [ $residue_name, '*-*-*' ],
            # Neither residue nor parameter names are defined.
            [ '*', '*-*-*' ],
        ],
        'dihedral_angle' => [
            # Both residue and parameter names are defined.
            [ $residue_name, $bond_parameter_name ],
            # Only bond parameter name is defined.
            [ '*', $bond_parameter_name ],
            # Only residue name is defined.
            [ $residue_name, '*-*-*-*' ],
            # Neither residue nor parameter names are defined.
            [ '*', '*-*-*-*' ],
        ]
    };

    for my $residue_and_bond_name_pair (
        @{ $residue_and_bond_name_pairs->{$bond_parameter_type} } ) {
        my $current_residue_name = $residue_and_bond_name_pair->[0];
        my $current_bond_parameter_names =
            alt_bond_parameter_names( $residue_and_bond_name_pair->[1] );

        for my $current_bond_parameter_name ( @{ $current_bond_parameter_names } ) {
            if( defined $rand_step &&
                defined $rand_seed &&
                exists $bond_parameters->{$current_residue_name} &&
                exists $bond_parameters->{$current_residue_name}
                                         {$current_bond_parameter_name} ) {
                if( $rand_step >
                    scalar @{ $bond_parameters->{$current_residue_name}
                                                {$current_bond_parameter_name}
                                                {'values'} } ){
                    return { 'residue' => $current_residue_name,
                             'name' => $bond_parameter_name,
                             'from' => $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'from'},
                             'to' => $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'to'},
                             'units' => $bond_parameters->{$current_residue_name}
                                                          {$current_bond_parameter_name}
                                                          {'units'},
                             'values' =>
                                 [ map { [ $bond_parameters->{$current_residue_name}
                                                             {$current_bond_parameter_name}
                                                             {'values'}[$_] ] }
                                   ( 0..$#{ $bond_parameters->{$current_residue_name}
                                                              {$current_bond_parameter_name}
                                                              {'values'} } ) ] };
                }

                my @shuffled_idxs =
                    shuffle( 0..$#{ $bond_parameters->{$current_residue_name}
                                                      {$current_bond_parameter_name}
                                                      {'values'} } );

                return { 'residue' => $current_residue_name,
                         'name' => $bond_parameter_name,
                         'from' => $bond_parameters->{$current_residue_name}
                                                     {$current_bond_parameter_name}
                                                     {'from'},
                         'to' => $bond_parameters->{$current_residue_name}
                                                     {$current_bond_parameter_name}
                                                     {'to'},
                         'units' => $bond_parameters->{$current_residue_name}
                                                      {$current_bond_parameter_name}
                                                      {'units'},
                         'values' =>
                             [ map { [ $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'values'}[$_] ] }
                               @shuffled_idxs[0..$rand_step-1] ] };
            }

            # TODO: optimise here as there are too many conditionals and checks
            # here.
            if( exists $bond_parameters->{$current_residue_name} &&
                exists $bond_parameters->{$current_residue_name}
                                         {$current_bond_parameter_name} ) {
                if( defined $bond_parameters->{$current_residue_name}
                                              {$current_bond_parameter_name}
                                              {'values'} &&
                    scalar @{ $bond_parameters->{$current_residue_name}
                                                {$current_bond_parameter_name}
                                                {'values'} } == 0 &&
                    exists $original_bond_parameters->{$bond_parameter_name} ) {
                    return { 'residue' => $current_residue_name,
                             'name' => $bond_parameter_name,
                             'from' => $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'from'},
                             'to' => $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'to'},
                             'units' => $bond_parameters->{$current_residue_name}
                                                          {$current_bond_parameter_name}
                                                          {'units'},
                             'values' =>
                                 [ [ $original_bond_parameters->{$bond_parameter_name}
                                                                {'value'} ] ] };
                } else {
                    return { 'residue' => $current_residue_name,
                             'name' => $bond_parameter_name,
                             'from' => $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'from'},
                             'to' => $bond_parameters->{$current_residue_name}
                                                         {$current_bond_parameter_name}
                                                         {'to'},
                             'units' => $bond_parameters->{$current_residue_name}
                                                          {$current_bond_parameter_name}
                                                          {'units'},
                             'values' =>
                                 [ map { [ $_ ] }
                                      @{ $bond_parameters->{$current_residue_name}
                                                           {$current_bond_parameter_name}
                                                           {'values'} } ] };
                }
            }
        }
    }

    return { 'values' =>
                 [ map { [ $_ ] }
                       @{ Sampling::sample_bond_parameters(
                              [ [ 0, 2 * $pi ] ],
                              $bond_parameter_count,
                              1,
                              ( $bond_parameter_type eq 'dihedral_angle' ? 0 : 1 )
                              ) } ] };
    }

1;
