package PseudoAtoms;

use strict;
use warnings;

use Exporter qw( import );
BEGIN {
our @EXPORT_OK = qw( calc_favourable_angle
                     calc_favourable_angles
                     calc_full_atom_energy
                     generate_library
                     generate_pseudo
                     generate_rotamer
                     lowest_energy_state
                     pairwise_rotamer_energy
                     replace_with_rotamer );
}

use Carp;
use Clone qw( clone );
use List::Util qw( max
                   shuffle );
use List::MoreUtils qw( uniq );
use Logging qw( info );
use threads;

use BondCombinations qw( bond_parameter_key_diff
                         combine_permuted_values
                         match_parameter_key
                         parameter_key );
use BondParameters qw( alt_bond_parameter_names
                       collect_bond_parameters
                       detect_bond_parameter_type
                       bendable_angles
                       filter_bond_parameters
                       rand_sweep_bond_parameters
                       rotatable_bonds
                       stretchable_bonds );
use BondProperties qw( hybridization );
use Combinatorics qw( permutation );
use ConnectAtoms qw( assign_hetatoms
                     assign_hetatoms_mainchain
                     connect_atoms
                     is_neighbour
                     is_second_neighbour
                     struct_conn_atom_ids
                     struct_conn_residue_keys );
use ForceField::Parameters;
use ForceField::Bonded qw( general );
use ForceField::NonBonded qw( general
                              hard_sphere
                              soft_sphere );
use Grid qw( grid_box
             identify_neighbour_cells );
use LinearAlgebra qw( mult_matrix_product );
use Measure qw( rmsd_sidechains );
use Moieties qw( missing_atom_names );
use Multiprocessing qw( threading );
use PDBxParser qw( atom_site_to_pdbx
                   create_pdbx_entry
                   determine_residue_keys
                   filter_new
                   filter_by_unique_residue_key
                   group_unique_residue_keys
                   split_by
                   unique_residue_key );
use Sampling qw( random_sequence
                 sample_bond_parameters );
use SidechainModels qw( rotation_translation );
use Version qw( $VERSION );

our $VERSION = $VERSION;

# --------------------------- Generation of pseudo-atoms ---------------------- #

#
# Generates hetero pseudo-atoms from atom models that are written in list of
# analytical matrices.
# Input:
#     $args->{atom_site} - atom site data structure (see PDBxParser). Must have
#     any sidechain model function applied to it (see SidechainModels.pm);
#     $args->{atom_specifier} - hash of hashes for selecting atoms by attributes
#     (see PDBxParser.pm);
#     $args->{angle_and_bond_values} - hash of arrays that describe possible
#     values of dihedral angles, bond lengths and angles:
#     Ex.: { 'chi1' => [ 0, 0.4, 1.5, 2.0 ],
#            'chi2' => [ 0, 2 ] };
#     $args->{last_atom_id} - last atom id for assigning new ids for pseud
#     atoms;
#     $args->{alt_group_id} - alternative group id that is used to distinguish
#     pseudo atoms. Very useful when generating rotamers.
#     $args->{selection_state} - adds/changes '[local]_selection_state' to
#     specified value.
# Output:
#     $pseudo_hetatom_site - atom site data structure for pseudo-atoms with
#     additional 'conformation' attribute.
#

sub generate_pseudo
{
    my ( $args ) = @_;
    my ( $parameters, $atom_site, $atom_specifier, $bond_parameter_values,
         $last_atom_id, $alt_group_id, $auth_alt_group_id, $selection_state,
         $options ) =
        ( $args->{'parameters'}, $args->{'atom_site'}, $args->{'atom_specifier'},
          $args->{'bond_parameter_values'}, $args->{'last_atom_id'},
          $args->{'alt_group_id'}, $args->{'auth_alt_group_id'},
          $args->{'selection_state'}, $args->{'options'} );

    $last_atom_id //= max( keys %{ $atom_site } );
    $alt_group_id //= 1;
    $auth_alt_group_id //= '?';
    $options //= {};

    my ( $verbose, $verbosity_level ) =
        ( $options->{'verbose'}, $options->{'verbosity_level'} );
    $verbose //= 0;
    $verbosity_level //= 0;

    my $sig_figs_max = $parameters->{'_[local]_constants'}{'sig_figs_max'};

    my %atom_site = %{ clone( $atom_site ) };
    my %pseudo_atom_site;

    my @atom_ids = @{ filter_new( \%atom_site,
                                  { 'include' => $atom_specifier,
                                    'return_data' => 'id' } ) };

    for my $atom_id ( @atom_ids ) {
        my $atom_name = $atom_site{"$atom_id"}{'label_atom_id'};
        my $conformation = $atom_site{"$atom_id"}{'conformation'};

        confess "$atom_name atom with id $atom_id lacks 'conformation' key."
            if ! defined $conformation;

        # Calculates current dihedral angles of rotatable bonds, bond lengths
        # and angle between bonds. Will be used for reseting dihedral angles to 0
        # degree angle and pinpointing the correct bond length and angle changes.
        my $residue_unique_key = unique_residue_key( $atom_site{$atom_id} );

        my %bond_parameters =
            %{ collect_bond_parameters( $atom_site, $atom_id )
                   ->{$residue_unique_key} };

        # Adjust changes to the existing values of the bond and angle parameters.
        my @bond_parameter_names = sort keys %bond_parameters;
        my @bond_parameter_values = ();
        for my $bond_parameter_name ( @bond_parameter_names  ) {
            my $alt_bond_parameter_name =
                $bond_parameters{"$bond_parameter_name"}{'alt_name'};
            if( exists $bond_parameter_values->{"$bond_parameter_name"} ) {
                push @bond_parameter_values,
                    [ map { $_ - $bond_parameters{"$bond_parameter_name"}{'value'} }
                          @{ $bond_parameter_values->{"$bond_parameter_name"} } ];
            } elsif( defined $alt_bond_parameter_name &&
                     exists $bond_parameter_values->{"$alt_bond_parameter_name"} ) {
                push @bond_parameter_values,
                    [ map { $_ - $bond_parameters{"$bond_parameter_name"}{'value'} }
                          @{ $bond_parameter_values->{"$alt_bond_parameter_name"} } ];
            } else {
                push @bond_parameter_values, [ 0.0 ];
            }
        }

        # Iterates through combinations of angles, lengths and evaluates
        # conformational model.
        for my $bond_parameter_comb (
            @{ permutation( scalar( @bond_parameter_names ), [],
                            \@bond_parameter_values, [] ) } ){

            my %bond_parameter_values =
                map {( $bond_parameter_names[$_] => $bond_parameter_comb->[$_] )}
                    0..$#bond_parameter_names;

            # TODO: make the dump similar to existing logs.
            {
                if( $verbose && $verbosity_level > 4 ) {
                    use Data::Dumper;
                    $Data::Dumper::Indent = 1;
                    $Data::Dumper::Sortkeys = 1;
                    $Data::Dumper::Deepcopy = 1;
                    $Data::Dumper::Deparse = 1;
                    print STDERR Dumper \%bond_parameter_values;
                    print STDERR Dumper $conformation;
                }
            }

            # Evaluates matrices.
            my ( $transf_atom_coord ) = @{
                mult_matrix_product( $conformation,
                                     { %bond_parameter_values, 'eta' => 0.0 } )
            };

            # Adds necessary PDBx entries to pseudo atom site.
            $last_atom_id++;
            create_pdbx_entry(
                { 'group_PDB' => $atom_site->{$atom_id}{'group_PDB'},
                  'atom_site' => \%pseudo_atom_site,
                  'id' => $last_atom_id,
                  'type_symbol' => $atom_site{$atom_id}{'type_symbol'},
                  'label_atom_id' => $atom_site{$atom_id}{'label_atom_id'},
                  'label_alt_id' => $alt_group_id,
                  'label_comp_id' => $atom_site{$atom_id}{'label_comp_id'},
                  'label_asym_id' => $atom_site{$atom_id}{'label_asym_id'},
                  'label_entity_id' => $atom_site{$atom_id}{'label_entity_id'},
                  'label_seq_id' => $atom_site{$atom_id}{'label_seq_id'},
                  'cartn_x' => sprintf( $sig_figs_max, $transf_atom_coord->[0][0] ),
                  'cartn_y' => sprintf( $sig_figs_max, $transf_atom_coord->[1][0] ),
                  'cartn_z' => sprintf( $sig_figs_max, $transf_atom_coord->[2][0] ),
                  'auth_asym_id' => $atom_site{$atom_id}{'auth_asym_id'},
                  'auth_seq_id' => $atom_site{$atom_id}{'auth_seq_id'},
                  'pdbx_auth_alt_id' => $auth_alt_group_id,
                  'pdbx_PDB_model_num' =>
                      $atom_site{$atom_id}{'pdbx_PDB_model_num'},
                } );

            # Adds atom id that pseudo atoms was made of.
            $pseudo_atom_site{$last_atom_id}{'origin_atom_id'} = $atom_id;

            # Adds hybridization, connection, conformation data from origin atom.
            $pseudo_atom_site{$last_atom_id}{'hybridization'} =
                $atom_site{$atom_id}{'hybridization'};

            # FIXME: be careful - it might produce contradictions between new
            # and old pseudo atoms.
            $pseudo_atom_site{$last_atom_id}{'connections'} =
                $atom_site{$atom_id}{'connections'};
            $pseudo_atom_site{$last_atom_id}{'connections_hetatom'} =
                $atom_site{$atom_id}{'connections_hetatom'};
            $pseudo_atom_site{$last_atom_id}{'conformation'} =
                $atom_site{$atom_id}{'conformation'};

            # Adds additional pseudo-atom flag for future filtering.
            $pseudo_atom_site{$last_atom_id}{'is_pseudo_atom'} = 1;

            # Adds selection state if it is defined.
            if( defined $selection_state ) {
                $pseudo_atom_site{$last_atom_id}{'[local]_selection_state'} =
                    $selection_state;
            }
        }
    }

    return \%pseudo_atom_site;
}

#
# Generates rotamers according to given angle values.
# Input:
#     $args->{'atom_site'} - atom site data structure (see PDBxParser);
#     $args->{'bond_parameter_values'} - name and value of bond parameters in
#     hash form.
#     $args->{'last_atom_id'} - last atom id for assigning new ids for pseudo
#     atoms;
#     $args->{'alt_group_id'} - alternative group id that is used to distinguish
#     pseudo atoms;
#     $args->{'set_missing_angles_to_zero'} - if angles are unknown, they are
#     set to 0 rad;
#     $args->{'keep_origin_id'} - keeps ids the same as original atom's. Very
#     useful when replacing existing residues.
# Output:
#     %generated_rotamers - atom site data structure with additional rotamer
#     data.
#

sub generate_rotamer
{
    my ( $args ) = @_;
    my ( $parameters, $atom_site, $bond_parameter_values, $last_atom_id,
         $alt_group_id, $set_missing_angles_to_zero, $keep_origin_id,
         $keep_origin_alt_id ) =
        ( $args->{'parameters'}, $args->{'atom_site'},
          $args->{'bond_parameter_values'}, $args->{'last_atom_id'},
          $args->{'last_atom_id'}, $args->{'set_missing_angles_to_zero'},
          $args->{'keep_origin_id'}, $args->{'keep_origin_alt_id'}, );

    $last_atom_id //= max( keys %{ $atom_site } );
    $alt_group_id //= 1;
    $set_missing_angles_to_zero //= 0;
    $keep_origin_id //= 0;
    $keep_origin_alt_id //= 0; # Has higher priority than $alt_group_id.

    my %atom_site = %{ clone( $atom_site ) };
    my %rotamer_atom_site;

    for my $residue_unique_key ( keys %{ $bond_parameter_values } ) {
        my ( undef, undef, undef, $residue_alt_id ) =
            split /,/, $residue_unique_key;
        $residue_alt_id =
            $keep_origin_alt_id ? $residue_alt_id : $alt_group_id;
        my $residue_site =
            filter_by_unique_residue_key( \%atom_site, $residue_unique_key, 1 );

        for my $atom_id ( sort { $a <=> $b } keys %{ $residue_site } ) {
            my $bond_parameters =
                collect_bond_parameters( $atom_site, $atom_id )
                    ->{$residue_unique_key};
            my %bond_parameters = (
                ( defined $bond_parameters ? %{ $bond_parameters } : () ),
            );

            if( ! %bond_parameters ) { next; }

            my %bond_values;
            for my $angle_name ( keys %bond_parameters ) {
                if( exists $bond_parameter_values->{"$residue_unique_key"}
                                                   {$angle_name} &&
                    defined $bond_parameter_values->{"$residue_unique_key"}
                                                    {$angle_name} ) {
                    $bond_values{$angle_name} =
                        [ $bond_parameter_values->{"$residue_unique_key"}
                                                  {$angle_name} ];
                } else {
                    if( $set_missing_angles_to_zero ) {
                        $bond_values{$angle_name} = [ 0.0 ];
                    } else {
                        $bond_values{$angle_name} =
                            [ $bond_parameters{$angle_name}{'value'} ];
                    }
                }
            }

            %rotamer_atom_site =
                ( %rotamer_atom_site,
                  %{ generate_pseudo( {
                      'parameters' => $parameters,
                      'atom_site' => { ( %atom_site, %rotamer_atom_site ) },
                      'atom_specifier' => { 'id' => [ $atom_id ] },
                      'bond_parameter_values' => \%bond_values,
                      'last_atom_id' => $last_atom_id,
                      'alt_group_id' => $residue_alt_id } ) } );
            $last_atom_id++;
        }
    }

    if( $keep_origin_id ) {
        my %rotamer_atom_site_old_ids;
        for my $atom_id ( keys %rotamer_atom_site ) {
            my $origin_id = $rotamer_atom_site{$atom_id}{'origin_atom_id'};
            $rotamer_atom_site{$atom_id}{'id'} = $origin_id;
            $rotamer_atom_site_old_ids{$origin_id}= $rotamer_atom_site{$atom_id};
        }
        return \%rotamer_atom_site_old_ids;
    }

    return \%rotamer_atom_site;
}

#
# Generates rotamer libraries by specified arguments that include atom
# movements and interactions between atoms.
# Input:
#     $args->{atom_site} - atom site data structure (see PDBxParser.pm);
#     $args->{residue_unique_keys} - array of unique residue keys
#     (see PDBxParser::unique_residue_key);
#     $args->{include_interactions} - selection data structure
#     (see PDBxParser::filter) that is used to select atoms that will be included
#     into calculations of energy;
#     $args->{bond_parameters} - bond parameter data structure by which rotation
#     or/and translation is made:
#     {
#       'chi1' => {
#           'angle_start' => 0.0,
#           'angle_step' => 36.0,
#           'angle_end' => 360.0,
#     };
#     $args->{rmsd} - include RMSD calculations;
#     $args->{conf_model} - possible sidechain movements described by sidechain
#     model functions in SidechainModels.pm;
#     $args->{interactions} - interaction models described by functions in
#     AtomInteractions.pm;
#     $args->{parameters} - parameters that are passed to interaction function;
#     atom to have in the rotamer according to potential function;
#     $args->{threads} - number of threads.
# Output:
#     %library_atom_site - atom site data structure with additional data.
#

sub generate_library
{
    my ( $args ) = @_;
    my $parameters = $args->{'parameters'};
    my $atom_site = $args->{'atom_site'};
    my $ref_atom_site = $args->{'ref_atom_site'};
    my $struct_conn = $args->{'struct_conn'};
    my $existing_bond_parameters = $args->{'existing_bond_parameters'};
    my $residue_unique_keys = $args->{'residue_unique_keys'};
    my $include_interactions = $args->{'include_interactions'};
    my $include_hetatoms = $args->{'include_hetatoms'};
    my $heteroatom_depth = $args->{'heteroatom_depth'};
    my $exclude_hetatom_connections = $args->{'exclude_hetatom_connections'};
    my $bond_parameters = $args->{'bond_parameters'};
    my $rmsd = $args->{'rmsd'};
    my $conf_model = $args->{'conf_model'};
    my $interactions = $args->{'interactions'};
    my $min_max_ratio = $args->{'min_max_ratio'};
    my $top_rank = $args->{'top_rank'};
    my $threads = $args->{'threads'};
    my $program_called_by = $args->{'program_called_by'};
    my $options = $args->{'options'};

    my $edge_length_interaction =
        $parameters->{'_[local]_constants'}{'edge_length_interaction'};
    my $interaction_atom_names = $parameters->{'_[local]_interaction_atom_names'};
    my $heteroatom_names = $parameters->{'_[local]_heteroatom_names'};
    my $cutoff_atom = $parameters->{'_[local]_constants'}{'cutoff_atom'};

    $ref_atom_site //= $atom_site;
    $struct_conn //= {};
    $existing_bond_parameters //= {};
    $conf_model //= 'rotation_only';
    $threads //= 1;
    $include_interactions //= { 'label_atom_id' => $interaction_atom_names };
    $include_hetatoms //= 0;
    $heteroatom_depth //= "Inf";
    $exclude_hetatom_connections //= {};
    $options //= {};

    my $do_bond_torsion =
        is_bond_parameter_present( $bond_parameters, 'dihedral_angle' );
    my $do_bond_stretching =
        is_bond_parameter_present( $bond_parameters, 'bond_length' );
    my $do_angle_bending =
        is_bond_parameter_present( $bond_parameters, 'bond_angle' );

    # Selection of potential function.
    my %potential_functions =
        ( 'composite'   => { 'non_bonded' => \&ForceField::NonBonded::general,
                             'bonded'     => \&ForceField::Bonded::general},
          'hard_sphere' => { 'non_bonded' => \&hard_sphere },
          'soft_sphere' => { 'non_bonded' => \&soft_sphere }, );

    my %rotamer_library;

    my $atom_site_groups =
        split_by( { 'atom_site' => $atom_site,
                    'attributes' => [ 'pdbx_PDB_model_num', 'label_alt_id' ],
                    'append_dot' => 1  } );

    for my $atom_site_identifier ( sort keys %{ $atom_site_groups } ) {
        my ( $pdbx_model_num, $alt_id ) = split /,/, $atom_site_identifier;
        my $current_atom_site =
            filter_new( $atom_site,
                        { 'include' =>
                              { 'id' => $atom_site_groups->{$atom_site_identifier}
                                                           {'atom_ids'} } } );

        connect_atoms( $parameters, $current_atom_site );
        hybridization( $parameters, $current_atom_site );

        my $assigned_hetatom_ids = [];
        my $related_unique_residue_keys = [];
        if( $include_hetatoms ) {
            $assigned_hetatom_ids =
                assign_hetatoms(
                    $parameters, $current_atom_site, $struct_conn,
                    { 'filter_unique_keys' => $residue_unique_keys,
                      'heteroatom_depth' => $heteroatom_depth,
                      'exclude_hetatom_connections' => $exclude_hetatom_connections,
                      'ref_atom_site' => $atom_site,
                      'keep_original' => 0 }
            );
            # my $assigned_hetatom_mainchain_ids =
            #     assign_hetatoms_mainchain(
            #         $parameters, $current_atom_site, $struct_conn,
            #         { 'filter_unique_keys' => $residue_unique_keys,
            #           'ref_atom_site' => $ref_atom_site,
            #           'keep_original' => 0 }
            # );
            $related_unique_residue_keys =
                struct_conn_residue_keys( $parameters,
                                          $current_atom_site,
                                          $struct_conn );
        }

        if( $do_bond_torsion ) {
            rotatable_bonds( $parameters,
                             $current_atom_site,
                             { 'include_hetatoms' => $include_hetatoms } );
        }
        if( $do_bond_stretching ) {
            stretchable_bonds( $parameters,
                               $current_atom_site,
                               { 'include_hetatoms' => $include_hetatoms } );
        }
        if( $do_angle_bending ) {
            bendable_angles( $parameters,
                             $current_atom_site,
                             { 'include_hetatoms' => $include_hetatoms } );
        }

        # Finds where CA of target residues are.
        my @target_atom_ids;
        for my $residue_unique_key ( @{ $residue_unique_keys } ) {
            my $residue_site = filter_by_unique_residue_key(
                $current_atom_site,
                $residue_unique_key,
                1
            );

            # Retrieves CA atoms as they are atoms where side-chains start of.
            my $atom_ca_id =
                filter_new( $residue_site,
                            { 'include' => {
                                'group_PDB' => [ 'ATOM' ],
                                'label_atom_id' => [ 'CA' ]
                              },
                              'return_data' => 'id' } )->[0];

            if( defined $atom_ca_id ) {
                push @target_atom_ids, $atom_ca_id;
            }

            # Adds hetero atom ids as target atoms if declared.
            next if ! $include_hetatoms;

            my $hetatom_ids =
                filter_new( $residue_site,
                            { 'include' => {
                                'group_PDB' => [ 'HETATM' ],
                                'label_atom_id' => $heteroatom_names
                              },
                              'return_data' => 'id' } );

            next if ! defined $hetatom_ids || ! @{ $hetatom_ids };

            push @target_atom_ids, @{ $hetatom_ids };
        }

        # Creates the grid box that has edge length of sum of all bonds of the
        # longest side-chain branch in arginine. Length: 3 * (C-C) + (C-N) + 2
        # * (C=N) + (N-H).
        # TODO: should consider using shorter distances, because bonds have limits
        # on maximum bending and having shorter edge length reduces calculation
        # time.
        my ( $grid_box, $target_cell_idxs ) =
            grid_box( $parameters, $current_atom_site, $edge_length_interaction,
                      \@target_atom_ids );

        my $neighbour_cells =
            identify_neighbour_cells( $grid_box, $target_cell_idxs );

        for my $cell ( sort { $a cmp $b } keys %{ $target_cell_idxs } ) {
            for my $target_atom_id ( @{ $target_cell_idxs->{$cell} } ) {
                my $residue_id =
                    $current_atom_site->{$target_atom_id}{'label_seq_id'};
                my $residue_name =
                    $current_atom_site->{$target_atom_id}{'label_comp_id'};
                my $residue_chain =
                    $current_atom_site->{$target_atom_id}{'label_asym_id'};
                my $auth_chain =
                    $current_atom_site->{$target_atom_id}{'auth_asym_id'};
                my $auth_residue_id =
                    $current_atom_site->{$target_atom_id}{'auth_seq_id'};

                my $residue_site =
                    filter_new( $current_atom_site,
                                { 'include' =>
                                  { 'pdbx_PDB_model_num' => [ $pdbx_model_num ],
                                    'label_alt_id' => [ $alt_id, q{.} ],
                                    'label_seq_id' => [ $residue_id ],
                                    'label_asym_id' => [ $residue_chain ],
                                    ( defined $auth_residue_id ?
                                      ( 'auth_seq_id' => [ $auth_residue_id ] ) : () ),
                                    ( defined $auth_chain ?
                                      ( 'auth_asym_id' => [ $auth_chain ] ) : () ) } } );
                my $residue_unique_key = determine_residue_keys(
                    $residue_site,
                    { 'exclude_dot' => 1 }
                )->[0];

                my $struct_conn_atom_ids = [];
                if( $include_hetatoms ) {
                    $struct_conn_atom_ids =
                        struct_conn_atom_ids(
                            $residue_site, $struct_conn,
                            { 'ref_atom_site' => $current_atom_site }
                        );
                }

                my @assigned_unique_keys = ();
                for my $hetatom_id ( sort @{ $assigned_hetatom_ids } ) {
                    my $hetatom_unique_key =
                        unique_residue_key( $current_atom_site->{$hetatom_id} );

                    next if ! exists $related_unique_residue_keys->{$residue_unique_key}
                                                                   {$hetatom_unique_key}
                                                                   {'related'};
                    next if $related_unique_residue_keys->{$residue_unique_key}
                                                          {$hetatom_unique_key}
                                                          {'mainchain'};

                    $residue_site->{$hetatom_id} =
                        $current_atom_site->{$hetatom_id};

                    push @assigned_unique_keys, $hetatom_unique_key;
                }

                my @missing_atom_names =
                    @{ missing_atom_names( $parameters, $residue_site ) };

                if( @missing_atom_names ) {
                    warn 'missing ' .
                        ( $#missing_atom_names > 0 ? 'atoms' : 'atom' ) .
                        ' in the residue ' . uc( $residue_name ) . $residue_id .
                        ': ' . join( ', ',  @missing_atom_names ) . "\n";
                }

                # Generates conformational models before checking for
                # clashes/interactions for given residues.
                if( $conf_model eq 'rotation_only' ) {
                    rotation_translation( $parameters, $residue_site,
                                          { 'ref_atom_site' =>
                                                $current_atom_site } );
                } else {
                    confess 'conformational model was not defined.';
                }

                my %interaction_site =
                    %{ filter_new( $current_atom_site,
                                   { 'include' =>
                                     { 'id' => $neighbour_cells->{$cell},
                                       %{ $include_interactions } } } ) };

                my $grouped_unique_residue_keys =
                    group_unique_residue_keys( [ $residue_unique_key,
                                                 @assigned_unique_keys ] );
                for my $unique_residue_keys ( @{ $grouped_unique_residue_keys } ) {
                    # First, checks bond, dihedral angles and bond length changes
                    # by step-by-step adding atoms to sidechains. This is called
                    # growing side chain.
                    my %options = %{ $options };
                    my ( $allowed_angles, $energy_threshold ) =
                        calc_favourable_angles(
                               { 'parameters' => $parameters,
                                 'atom_site' => $current_atom_site,
                                 'residue_unique_keys' => $unique_residue_keys,
                                 'interaction_site' => \%interaction_site,
                                 'bond_parameters' => $bond_parameters,
                                 'existing_bond_parameters' =>
                                     $existing_bond_parameters,
                                 'include_hetatoms' => $include_hetatoms,
                                 'non_bonded_potential' =>
                                     $potential_functions{$interactions}{'non_bonded'},
                                 'bonded_potential' =>
                                     $potential_functions{$interactions}{'bonded'},
                                 'min_max_ratio' => $min_max_ratio,
                                 'top_rank' => $top_rank,
                                 'threads' => $threads,
                                 'options' => $options } );

                    next if ! @{ $allowed_angles };

                    # Then, re-checks if each atom of the rotamer obey energy
                    # cutoffs.
                    my $all_bond_parameters =
                        collect_bond_parameters( $residue_site );
                    my %bond_parameters =
                        map  { %{ $all_bond_parameters->{$_} } }
                        grep { exists $all_bond_parameters->{$_} }
                            @{ $unique_residue_keys };
                    %bond_parameters =
                        %{ filter_bond_parameters( $parameters,
                                                   $residue_site,
                                                   \%bond_parameters,
                                                   $bond_parameters ) };

                    # TODO: a good place to make an parameter name sorting function.
                    my @bond_parameter_names =
                        sort { $bond_parameters{$a}{'order'} <=>
                               $bond_parameters{$b}{'order'} ||
                               $bond_parameters{$a}{'rank'} <=>
                               $bond_parameters{$b}{'rank'} ||
                               $a cmp $b }
                        keys %bond_parameters;

                    my ( $allowed_angles_full, $energy_sums, $rmsds ) =
                        ( [], [], [] );
                    foreach( 0..1 ) {  # Currently, there are only two cycles.
                        ( $allowed_angles_full, $energy_sums, $rmsds ) =
                            @{ threading(
                                   \&calc_full_atom_energy,
                                   { 'parameters' => $parameters,
                                     'atom_site' => $current_atom_site,
                                     'residue_unique_keys' => $unique_residue_keys,
                                     'bond_parameter_names' => \@bond_parameter_names,
                                     'interaction_site' => \%interaction_site,
                                     'energy_threshold' => $energy_threshold,
                                     'non_bonded_potential' =>
                                         $potential_functions{$interactions}{'non_bonded'},
                                     'bonded_potential' =>
                                         $potential_functions{$interactions}{'bonded'},
                                     ( $rmsd ? ( 'rmsd' => 1 ): ()  ),
                                     'options' => $options },
                                   [ $allowed_angles ],
                                   $threads ) };

                        # # NOTE: Keeping commented code for coverage tests as
                        # # multi-threading cannot be processed.
                        # ( $allowed_angles_full, $energy_sums, $rmsds ) =
                        #     @{ calc_full_atom_energy(
                        #            { 'parameters' => $parameters,
                        #              'atom_site' => $current_atom_site,
                        #              'residue_unique_keys' => $unique_residue_keys,
                        #              'bond_parameter_names' => \@bond_parameter_names,
                        #              'interaction_site' => \%interaction_site,
                        #              'energy_threshold' => $energy_threshold,
                        #              'non_bonded_potential' =>
                        #                  $potential_functions{$interactions}{'non_bonded'},
                        #              'bonded_potential' =>
                        #                  $potential_functions{$interactions}{'bonded'},
                        #              ( $rmsd ? ( 'rmsd' => 1 ): ()  ),
                        #              'options' => $options },
                        #            [ $allowed_angles ] ) };

                        last if @{ $allowed_angles_full };
                        last if $energy_threshold->{'hetatom'} >=
                            $parameters->{'_[local]_force_field'}{'cutoff_hetatom_max'};

                        $energy_threshold->{'hetatom'} =
                            $parameters->{'_[local]_force_field'}{'cutoff_hetatom_max'};
                    }

                    for( my $i = 0; $i <= $#{ $allowed_angles_full }; $i++  ) {
                        my %angles =
                            map { my $angle_id = $_ + 1;
                                  ( $bond_parameter_names[$_] =>
                                    $allowed_angles_full->[$i][$_] ) }
                                ( 0..$#{ $allowed_angles_full->[$i] } );
                        my %atom_ids = ();
                        my %origin_atom_ids = ();
                        my %site_ids = ();
                        my %terminal_atom_data = ();
                        for my $angle_name ( keys %angles ) {
                            $atom_ids{$angle_name} =
                                $bond_parameters{$angle_name}{'atom_ids'};

                            for my $atom_id ( @{ $atom_ids{$angle_name} } ) {
                                my $origin_atom_id =
                                    $current_atom_site->{$atom_id}{'origin_atom_id'};

                                if( ! defined $origin_atom_id) {
                                    push @{ $origin_atom_ids{$angle_name} }, $atom_id;
                                    push @{ $site_ids{$angle_name} }, undef;
                                    next;
                                }

                                push @{ $origin_atom_ids{$angle_name} }, $origin_atom_id;

                                if( exists $atom_site->{$origin_atom_id}{'ligand_site_id'} ) {
                                    push @{ $site_ids{$angle_name} },
                                        $atom_site->{$origin_atom_id}{'ligand_site_id'};
                                } else {
                                    push @{ $site_ids{$angle_name} }, undef;
                                }
                            }

                            my ( $terminal_atom_id ) =
                                reverse @{ $bond_parameters{$angle_name}{'atom_ids'} };
                            $terminal_atom_data{$angle_name} = {
                                map { $_ => $current_atom_site->{$terminal_atom_id}{$_} }
                                    ( 'id', 'label_comp_id', 'label_atom_id',
                                      'label_seq_id', 'label_asym_id',
                                      'label_alt_id', 'pdbx_PDB_model_num',
                                      'auth_seq_id', 'auth_asym_id',
                                      'pdbx_auth_alt_id' )
                            };
                        }

                        my $rotamer_energy_sum = $energy_sums->[$i];
                        # HACK: check if the energy sums are correct after the
                        # addition of additional residue unique keys.
                        if( defined $rotamer_energy_sum ) {
                            push @{ $rotamer_library{$residue_unique_key} },
                                { 'angles' => \%angles,
                                  'atom_ids' => \%atom_ids,
                                  'origin_atom_ids' => \%origin_atom_ids,
                                  'site_ids' => \%site_ids,
                                  'terminal_atom_data' => \%terminal_atom_data,
                                  'potential' => $interactions,
                                  'potential_energy_value' => $energy_sums->[$i],
                                  ( $rmsd ? ( 'rmsd' => $rmsds->[$i][-1] ) : () ) };
                        }
                    }
                }
            }
        }
    }

    return \%rotamer_library;
}

#
# Calculates favourable rotamer dihedral, bond angles and bond length changes
# for a given residue.
# Input:
#     $args->{atom_site} - atom site data structure (see PDBxParser.pm);
#     $args->{residue_unique_key} - unique residue key
#     (see PDBxParser::unique_residue_key);
#     $args->{interaction_site} - atom data structure that is included into
#     energy calculations;
#     $args->{bond_parameters} - bond parameter data structure by which
#     conformation is made.
#     $args->{non_bonded_potential} - reference to the potential function that is
#     used for calculating energy of non-bonded atoms;
#     $args->{non_bonded_potential} - reference to the potential function that is
#     used for calculating energy of bonded atoms;
#     $args->{parameters} - parameters that are passed to interaction function;
#     $args->{threads} - number of threads.
# Output:
#     @allowed_bond_parameters - list of groups of allowed bond parameters.
#     Ex.: ( [ 0.00, 3.14 ], [ 3.14, 6.28 ] ).
#

sub calc_favourable_angles
{
    my ( $args ) = @_;

    my ( $parameters, $atom_site, $residue_unique_keys, $interaction_site,
         $bond_parameters, $existing_bond_parameters, $include_hetatoms,
         $bond_parameter_count, $non_bonded_potential, $bonded_potential,
         $min_max_ratio, $top_rank, $threads, $rand_step, $rand_seed,
         $rand_sweep, $program_called_by, $verbose, $verbosity_level ) = (
        $args->{'parameters'},
        $args->{'atom_site'},
        $args->{'residue_unique_keys'},
        $args->{'interaction_site'},
        $args->{'bond_parameters'},
        $args->{'existing_bond_parameters'},
        $args->{'include_hetatoms'},
        $args->{'bond_parameter_count'},
        $args->{'non_bonded_potential'},
        $args->{'bonded_potential'},
        $args->{'min_max_ratio'},
        $args->{'top_rank'},
        $args->{'threads'},
        $args->{'options'}{'rand_step'},
        $args->{'options'}{'rand_seed'},
        $args->{'options'}{'rand_sweep'},
        $args->{'options'}{'program_called_by'},
        $args->{'options'}{'verbose'},
        $args->{'options'}{'verbosity_level'},
    );

    $existing_bond_parameters //= {};
    $bond_parameter_count //= 20;
    $rand_seed //= 23;
    $include_hetatoms //= 0;
    $verbose //= 0;
    $verbosity_level //= 0;

    my %existing_bond_parameters = %{ clone $existing_bond_parameters };
    my $heteroatom_names = $parameters->{'_[local]_heteroatom_names'};
    my $pi = $parameters->{'_[local]_constants'}{'pi'};

    my $residue_site = {
        map { %{ filter_by_unique_residue_key( $atom_site, $_, 1 ) } }
           @{ $residue_unique_keys }
    };

    my ( $any_key ) =
        grep { $residue_site->{$_}{'group_PDB'} ne 'HETATM' }
        keys %{ $residue_site };

    return [] if ! defined $any_key;

    my $residue_name = $residue_site->{$any_key}{'label_comp_id'};

    my $start_atom_ids =
        filter_new( $residue_site,
                    { 'include' => { 'label_atom_id' => [ 'CA', 'CB' ] },
                      'exclude' => { 'group_PDB' => [ 'HETATM' ] },
                      'return_data' => 'id' } );

    if( ( ! defined $start_atom_ids || ! @{ $start_atom_ids } ) &&
        $include_hetatoms ) {
        $start_atom_ids =
            filter_new( $residue_site,
                        { 'include' => {
                            'group_PDB' => [ 'HETATM' ],
                            'label_atom_id' => $heteroatom_names,
                          },
                          'return_data' => 'id' } );
    }

    my %visited_atom_ids = map { $_ => 1 } @{ $start_atom_ids };
    my @next_atom_ids = ();
    for my $start_atom_id ( @{ $start_atom_ids } ) {
        if( defined $residue_site->{$start_atom_id}{'connections'}  ) {
            push @next_atom_ids,
                grep { ! $visited_atom_ids{$_} }
                    @{ $residue_site->{$start_atom_id}{'connections'} };
        }
        if( defined $residue_site->{$start_atom_id}{'connections_hetatom'} ) {
            push @next_atom_ids,
                grep { ! $visited_atom_ids{$_} }
                    @{ $residue_site->{$start_atom_id}{'connections_hetatom'} };
        }
    }

    my %energy_threshold = (
        'atom' => $parameters->{'_[local]_force_field'}{'cutoff_atom'},
        'hetatom' => $parameters->{'_[local]_force_field'}{'cutoff_atom'}
    );

    # TODO: should be moved to separate function.
    if( $rand_sweep && ! $rand_step ) {
        my $residue_bond_parameters = collect_bond_parameters( $residue_site );
        my %residue_bond_parameters =
            map  { %{ $residue_bond_parameters->{$_} } }
            grep { exists $residue_bond_parameters->{$_} }
                @{ $residue_unique_keys };
        %residue_bond_parameters =
            %{ filter_bond_parameters( $parameters,
                                       $residue_site,
                                       \%residue_bond_parameters,
                                       $bond_parameters ) };

        my $sweep_bond_parameters =
            rand_sweep_bond_parameters( $parameters,
                                        \$residue_site,
                                        \%residue_bond_parameters,
                                        $rand_sweep );
    }

    my %all_bond_parameters = ();
    my %bond_combinations = ();
    my %energy_combinations = ();
    my %visited_bond_parameters = ();
    while( scalar( @next_atom_ids ) != 0 ) {
        my @neighbour_atom_ids;
        for my $atom_id ( @next_atom_ids ) {
            my $all_bond_parameters =
                collect_bond_parameters( $residue_site, $atom_id );
            my %bond_parameters =
                map  { %{ $all_bond_parameters->{$_} } }
                grep { exists $all_bond_parameters->{$_} }
                    @{ $residue_unique_keys };
            %bond_parameters =
                %{ filter_bond_parameters( $parameters,
                                           $residue_site,
                                           \%bond_parameters,
                                           $bond_parameters ) };

            next if ! %bond_parameters;

            foreach( keys %bond_parameters ) {
                next if exists $all_bond_parameters{$_};
                $all_bond_parameters{$_} = clone $bond_parameters{$_};
            }

            my @parameter_names_visited =
                sort { $bond_parameters{$a}{'order'} <=>
                       $bond_parameters{$b}{'order'} ||
                       $bond_parameters{$a}{'rank'} <=>
                       $bond_parameters{$b}{'rank'} ||
                       $a cmp $b }
                grep { exists $visited_bond_parameters{$_} }
                keys %bond_parameters;
            my %parameter_names_visited =
                map { $_ => 1 } @parameter_names_visited;
            my @parameter_names_sorted =
                sort { $bond_parameters{$a}{'order'} <=>
                       $bond_parameters{$b}{'order'} ||
                       $bond_parameters{$a}{'rank'} <=>
                       $bond_parameters{$b}{'rank'} ||
                       $a cmp $b }
                keys %bond_parameters;

            # Prioritising order of bond parameter names that were already
            # visited.
            my %parameter_names_sorted = ();
            for my $parameter_name ( @parameter_names_sorted ) {
                if( exists $parameter_names_visited{$parameter_name} ) {
                    $parameter_names_sorted{$parameter_name} = 1;
                } else {
                    $parameter_names_sorted{$parameter_name} = 0;
                }
            }

            @parameter_names_sorted =
                sort { $parameter_names_sorted{$b} <=>
                       $parameter_names_sorted{$a} ||
                       $bond_parameters{$a}{'order'} <=>
                       $bond_parameters{$b}{'order'} ||
                       $bond_parameters{$a}{'rank'} <=>
                       $bond_parameters{$b}{'rank'} ||
                       $a cmp $b }
                keys %bond_parameters;

            my $unique_residue_key =
                unique_residue_key( $residue_site->{$atom_id} );

            my @ranges = ();  # For random selection.
            my @bond_parameter_names = ();  # For random selection.
            for my $i ( 0..$#parameter_names_sorted ) {
                my $parameter_name = $parameter_names_sorted[$i];
                next if exists $visited_bond_parameters{$parameter_name};

                my $parameter_key_prev =
                    parameter_key( \@parameter_names_visited );

                $visited_bond_parameters{$parameter_name} = 1;
                push @parameter_names_visited, $parameter_name;

                @parameter_names_visited =
                    sort { $parameter_names_sorted{$b} <=>
                           $parameter_names_sorted{$a} ||
                           $bond_parameters{$a}{'order'} <=>
                           $bond_parameters{$b}{'order'} ||
                           $bond_parameters{$a}{'rank'} <=>
                           $bond_parameters{$b}{'rank'} ||
                           $a cmp $b }
                    @parameter_names_visited;
                $parameter_names_visited{$parameter_name} = 1;

                # TODO: can be optimised by analysing previous bond parameter
                # combinations.
                my $parameter_key = parameter_key( \@parameter_names_visited );
                if( exists $existing_bond_parameters{$unique_residue_key}
                                                    {$parameter_key} ) {
                    $bond_combinations{$parameter_key} =
                        clone $existing_bond_parameters{$unique_residue_key}
                                                       {$parameter_key}
                                                       {'bond_combinations'};
                    $energy_combinations{$parameter_key} =
                        clone $existing_bond_parameters{$unique_residue_key}
                                                       {$parameter_key}
                                                       {'energy_combinations'};
                    next;
                }

                # Default parameters assigned if non existant.
                my $default_allowed_bond_parameters =
                    default_bond_parameter_values(
                           $parameters,
                           $bond_parameters,
                           $residue_name,
                           $parameter_name,
                           $bond_parameter_count,
                           { 'rand_seed' => $rand_seed,
                             'rand_step' => $rand_step,
                             'original_bond_parameters' =>
                                 \%bond_parameters } );

                if( defined $rand_step ) {
                    my $units = $default_allowed_bond_parameters->{'units'};
                    my $from =
                        $units eq 'degrees' ?
                        $default_allowed_bond_parameters->{'from'} * $pi / 180.0:
                        $default_allowed_bond_parameters->{'from'};
                    my $to =
                        $units eq 'degrees' ?
                        $default_allowed_bond_parameters->{'to'} * $pi / 180.0 :
                        $default_allowed_bond_parameters->{'to'};

                    push @ranges, [ $from, $to ];
                    push @bond_parameter_names, $parameter_name;

                    next if $i < $#parameter_names_sorted;
                }

                my @default_allowed_bond_parameters = ();
                my @default_allowed_energies = ();
                if( defined $rand_step ) {
                    # Previous parameter key has to be updated as some bond
                    # parameters can be added all at the same time.
                    if( $parameter_key_prev ) {
                        my $parameter_subkey =
                            $#bond_parameter_names > 0 ?
                            join ',',
                            @bond_parameter_names[0..$#bond_parameter_names-1] :
                            $bond_parameter_names[0];
                        $parameter_key_prev =~ s/,\Q${parameter_subkey}\E//pg;
                        $parameter_key_prev =
                            match_parameter_key( $parameter_key_prev,
                                                 [ sort keys %bond_combinations ] );
                    }
                    @default_allowed_bond_parameters =
                        @{ random_sequence( \@ranges, $rand_step ) };
                    @default_allowed_energies =
                        map { [ 0.0 ] } @default_allowed_bond_parameters;
                } else {
                    @default_allowed_bond_parameters =
                        @{ $default_allowed_bond_parameters->{'values'} } ;
                    @default_allowed_energies =
                        map { [ 0.0 ] } @default_allowed_bond_parameters;
                }

                # Bond parameters are for scanning.
                if( ! $parameter_key_prev ) {
                    $bond_combinations{$parameter_key} =
                        clone \@default_allowed_bond_parameters;
                    $energy_combinations{$parameter_key} =
                        clone \@default_allowed_energies;
                } else {
                    $bond_combinations{$parameter_key} =
                        permutation( 2, [],
                                     [ $bond_combinations{$parameter_key_prev},
                                       \@default_allowed_bond_parameters ], [] );
                    $energy_combinations{$parameter_key} =
                        permutation( 2, [],
                                     [ $energy_combinations{$parameter_key_prev},
                                       \@default_allowed_energies ], [] );

                    # Flattens parameter pairs: [ [ 1 ], [ 2 ] ] =>[ [ 1, 2 ] ].
                    $bond_combinations{$parameter_key} =
                        [ map { [ @{ $_->[0] }, @{ $_->[1] } ] }
                             @{ $bond_combinations{$parameter_key} } ];
                    $energy_combinations{$parameter_key} =
                        [ map { [ $_->[0][0] ] }
                             @{ $energy_combinations{$parameter_key} } ];

                    # Reorders bond parameter and energy combination lists if
                    # the bond paramter names are sorted differently with
                    # reference to previously calculated angles.
                    my $parameter_key_comb = join( ',',
                        ( split( /,/, $parameter_key_prev ) ),
                        ( @bond_parameter_names ?
                          @bond_parameter_names : ( $parameter_name ) )
                    );

                    my $parameter_key_diff =
                        bond_parameter_key_diff( $parameter_key,
                                                 $parameter_key_comb );

                    for my $i ( 0..$#{ $bond_combinations{$parameter_key} } ) {
                        my @reordered_bond_comb = ();
                        for my $name (
                            sort { $parameter_key_diff->{$a}{'target_pos'} <=>
                                   $parameter_key_diff->{$b}{'target_pos'} }
                            keys %{ $parameter_key_diff } ) {
                            my $ref_pos = $parameter_key_diff->{$name}{'ref_pos'};
                            push @reordered_bond_comb,
                                $bond_combinations{$parameter_key}[$i][$ref_pos];
                        }
                        $bond_combinations{$parameter_key}[$i] =
                            \@reordered_bond_comb;
                    }
                }
            }

            # Marks visited atoms.
            $visited_atom_ids{$atom_id} = 1;

            # Marks neighbouring atoms.
            push @neighbour_atom_ids,
                @{ $atom_site->{$atom_id}{'connections'} };
            push @neighbour_atom_ids,
                @{ $atom_site->{$atom_id}{'connections_hetatom'} }
            if $include_hetatoms &&
                defined $atom_site->{$atom_id}{'connections_hetatom'};

            # Starts calculating potential energy.
            my $parameter_key_sorted =
                match_parameter_key( parameter_key( \@parameter_names_sorted ),
                                     [ sort keys %bond_combinations ] );
            my ( $next_allowed_bond_parameters, $next_allowed_energies ) =
                ( [], [] );
            foreach( 0..1 ) {  # Currently, there are only two cycles.
                ( $next_allowed_bond_parameters, $next_allowed_energies ) =
                    @{ threading(
                           \&calc_favourable_angle,
                           { 'parameters' => $parameters,
                             'atom_site' => $atom_site,
                             'atom_id' => $atom_id,
                             'bond_parameters' => \%bond_parameters,
                             'bond_parameter_names' => \@parameter_names_sorted,
                             'interaction_site' => $interaction_site,
                             'energy_threshold' => \%energy_threshold,
                             'non_bonded_potential' => $non_bonded_potential,
                             'bonded_potential' => $bonded_potential,
                             'options' => $args->{'options'} },
                           [ $bond_combinations{$parameter_key_sorted},
                             $energy_combinations{$parameter_key_sorted} ],
                           $threads ) };

                # # NOTE: Keeping commented code for coverage tests as
                # # multi-threading cannot be processed.
                # ( $next_allowed_bond_parameters, $next_allowed_energies ) =
                #     @{ calc_favourable_angle(
                #            { 'parameters' => $parameters,
                #              'atom_site' => $atom_site,
                #              'atom_id' => $atom_id,
                #              'bond_parameters' => \%bond_parameters,
                #              'bond_parameter_names' => \@parameter_names_sorted,
                #              'interaction_site' => $interaction_site,
                #              'energy_threshold' => \%energy_threshold,
                #              'non_bonded_potential' => $non_bonded_potential,
                #              'bonded_potential' => $bonded_potential,
                #              'options' => $args->{'options'} },
                #            [ $bond_combinations{$parameter_key_sorted},
                #              $energy_combinations{$parameter_key_sorted} ] ) };

                last if $atom_site->{$atom_id}{'group_PDB'} eq 'ATOM';
                last if @{ $next_allowed_bond_parameters };

                $energy_threshold{'hetatom'} =
                    $parameters->{'_[local]_force_field'}{'cutoff_hetatom_max'};
            }

            # TODO: all the parameter threshold handling should be carefully
            # re-checked.
            if( defined $min_max_ratio &&
                @{ $next_allowed_bond_parameters } &&
                ! exists $existing_bond_parameters{$unique_residue_key}
                                                  {$parameter_key_sorted} ) {
                my @energy_values_sorted =
                    sort { $a->[0] <=> $b->[0] } @{ $next_allowed_energies };

                my $min_energy_value = $energy_values_sorted[0][0];
                my $max_energy_value = $energy_values_sorted[-1][0];

                my $min_max_energy_cutoff =
                    $min_energy_value +
                    ( $max_energy_value - $min_energy_value ) *
                    $min_max_ratio;

                my @updated_next_allowed_bond_parameters = ();
                my @updated_next_allowed_energies = ();
                for my $i ( 0..$#{ $next_allowed_bond_parameters } ) {
                    next if $next_allowed_energies->[$i][0] >=
                        $min_max_energy_cutoff;

                    push @updated_next_allowed_bond_parameters,
                        $next_allowed_bond_parameters->[$i];
                    push @updated_next_allowed_energies,
                        $next_allowed_energies->[$i];
                }

                $next_allowed_bond_parameters =
                    \@updated_next_allowed_bond_parameters;
                $next_allowed_energies =
                    \@updated_next_allowed_energies;
            }

            if( defined $top_rank &&
                @{ $next_allowed_bond_parameters } &&
                ! exists $existing_bond_parameters{$unique_residue_key}
                                                  {$parameter_key_sorted} ) {
                if( scalar @{ $next_allowed_bond_parameters } > $top_rank ) {
                    my @updated_next_allowed_bond_parameters = ();
                    my @updated_next_allowed_energies = ();

                    my %track_idxs = ();
                    for my $i ( 0..$#{ $next_allowed_bond_parameters } ) {
                        $track_idxs{$i} = {
                            'index' => $i,
                            'energy' => $next_allowed_energies->[$i][0]
                        };
                    }

                    my $count = 0;
                    for my $i ( sort { $track_idxs{$a}{'energy'} <=>
                                       $track_idxs{$b}{'energy'} ||
                                       $a <=> $b }
                                keys %track_idxs ) {
                        $track_idxs{$i}{'sorted_index'} = $count;
                        $count++;
                    }

                    for my $i ( sort { $track_idxs{$a}{'index'} <=>
                                       $track_idxs{$b}{'index'} }
                                keys %track_idxs ) {
                        next if $track_idxs{$i}{'sorted_index'} >= $top_rank;

                        push @updated_next_allowed_bond_parameters,
                            $next_allowed_bond_parameters->[$i];
                        push @updated_next_allowed_energies,
                            $next_allowed_energies->[$i];
                    }

                    $next_allowed_bond_parameters =
                        \@updated_next_allowed_bond_parameters;
                    $next_allowed_energies =
                        \@updated_next_allowed_energies;
                }
            }

            if( scalar @{ $next_allowed_bond_parameters } > 0 ) {
                $bond_combinations{$parameter_key_sorted} =
                    $next_allowed_bond_parameters;
                $energy_combinations{$parameter_key_sorted} =
                    $next_allowed_energies;
                print info(
                    { message =>
                          $residue_site->{$atom_id}{'pdbx_PDB_model_num'} . " " .
                          $residue_site->{$atom_id}{'label_asym_id'} . " " .
                          $residue_site->{$atom_id}{'label_seq_id'} . " " .
                          $residue_site->{$atom_id}{'label_alt_id'} . " " .
                          $residue_site->{$atom_id}{'label_comp_id'} . " " .
                          $residue_site->{$atom_id}{'label_atom_id'} . " " .
                          join( ',', grep { ! exists $visited_bond_parameters{$_} }
                                     @parameter_names_sorted ) . " " .
                          scalar( @{ $energy_combinations{$parameter_key_sorted} } ) . "\n",
                      program => $program_called_by }
                    ) if $verbose && $verbosity_level > 0;
            } else {
                return [];
            }
        }

        # Determines next atoms that should be visited.
        @next_atom_ids = (); # Resets value for the new ones to be
                             # appended.
        for my $neighbour_atom_id ( uniq @neighbour_atom_ids ) {
            next if $visited_atom_ids{$neighbour_atom_id};
            next if ! exists $residue_site->{$neighbour_atom_id};
            push @next_atom_ids, $neighbour_atom_id;
        }
    }

    # Collecting all the allowed bond parameters.
    my @parameter_names_all =
        sort { $all_bond_parameters{$a}{'order'} <=>
               $all_bond_parameters{$b}{'order'} ||
               $all_bond_parameters{$a}{'rank'} <=>
               $all_bond_parameters{$b}{'rank'} ||
               $a cmp $b }
        keys %all_bond_parameters;
    my $allowed_bond_parameters =
        combine_permuted_values( \%bond_combinations, \@parameter_names_all );

    return $allowed_bond_parameters, \%energy_threshold;
}

#
# Calculates energy values for given rotamer bond parameters.
# Input:
#     $args->{atom_site} - atom site data structure (see PDBxParser.pm);
#     $args->{atom_id} - atom id;
#     $args->{bond_parameters} - bond parameter data structure;
#     $args->{interaction_site} - atom data structure that is included into
#     energy calculations;
#     $args->{non_bonded_potential} - reference to the potential function that is
#     used for calculating energy of non-bonded atoms;
#     $args->{non_bonded_potential} - reference to the potential function that is
#     used for calculating energy of bonded atoms;
#     $args->{parameters} - parameters that are passed to interaction function.
# Output:
#     @allowed_bond_parameters - list of groups of allowed bond parameters.
#     Ex.: ( [ 0.00, 3.14 ], [ 3.14, 6.28 ] );
#     @allowed_energies - list of energies of the allowed bond parameters.
#     Ex.: ( [ -2.32 ], [ -15.01 ] ).
#

sub calc_favourable_angle
{
    my ( $args, $array_blocks ) = @_;

    my ( $parameters, $atom_site, $atom_id, $bond_parameters,
         $bond_parameter_names, $interaction_site, $non_bonded_potential,
         $bonded_potential, $energy_threshold, $options ) = (
        $args->{'parameters'},
        $args->{'atom_site'},
        $args->{'atom_id'},
        $args->{'bond_parameters'},
        $args->{'bond_parameter_names'},
        $args->{'interaction_site'},
        $args->{'non_bonded_potential'},
        $args->{'bonded_potential'},
        $args->{'energy_threshold'},
        $args->{'options'},
    );

    my %options = defined $options ? %{ $options } : ();
    $options{'atom_site'} = $atom_site;
    my ( $verbose, $verbosity_level ) =
        ( $options->{'verbose'}, $options->{'verbosity_level'} );

    $energy_threshold //= {
        'atom' => $parameters->{'_[local]_force_field'}{'cutoff_atom'},
        'hetatom' => $parameters->{'_[local]_force_field'}{'cutoff_atom'}
    };
    $verbose //= 0;
    $verbosity_level //= 0;

    # TODO: a good place to make an parameter name sorting function.
    my @bond_parameter_names = ();
    if( defined $bond_parameter_names ) {
        @bond_parameter_names = @{ $bond_parameter_names };
    } else {
        @bond_parameter_names =
            sort { $bond_parameters->{$a}{'order'} <=>
                   $bond_parameters->{$b}{'order'} ||
                   $bond_parameters->{$a}{'rank'} <=>
                   $bond_parameters->{$b}{'rank'} ||
                   $a cmp $b }
            keys %{ $bond_parameters };
    }

    my @allowed_bond_parameters;
    my @allowed_energies;
    for( my $i = 0; $i <= $#{ $array_blocks->[0] }; $i++ ) {
        my $bond_parameter_values = $array_blocks->[0][$i];
        my $energies = $array_blocks->[1][$i][0];

        my %bond_parameters =
            map { $bond_parameter_names[$_] => [ $bond_parameter_values->[$_] ] }
                ( 0..$#bond_parameter_names );

        # TODO: verbosity level should be moved as the logic starts to get
        # larger.
        if( $verbose && $verbosity_level > 3 ) {
            for my $bond_parameter_name ( sort keys %bond_parameters ) {
                print info(
                    { message => 'DEE bond parameter values: ' . $bond_parameter_name .
                          ' = ' . $bond_parameters{$bond_parameter_name}->[0] . "\n",
                      program => $options->{'program_called_by'} } );
            }
        }

        my $pseudo_atom_site =
            generate_pseudo( { 'parameters' => $parameters,
                               'atom_site' => $atom_site,
                               'atom_specifier' => { 'id' => [ "$atom_id" ] },
                               'bond_parameter_values' => \%bond_parameters,
                               'options' => $options } );
        my $pseudo_atom_id = ( keys %{ $pseudo_atom_site } )[0];
        my $pseudo_origin_id =
            $pseudo_atom_site->{$pseudo_atom_id}{'origin_atom_id'};

        my $energy_cutoff =
            $pseudo_atom_site->{$pseudo_atom_id}{'group_PDB'} eq 'HETATM' ?
            $energy_threshold->{'hetatom'} :
            $energy_threshold->{'atom'};

        my $potential_energy = 0; # TODO: look if here should be zeros.
        my $potential_sum = 0;

        # Calculation of potential energy of non-bonded atoms.
        foreach my $interaction_id ( sort { $a <=> $b }
                                     keys %{ $interaction_site } ) {
            if( ( ! is_neighbour( $atom_site,
                                  $pseudo_origin_id,
                                  $interaction_id ) ) &&
                ( ! is_second_neighbour( $atom_site,
                                         $pseudo_origin_id,
                                         $interaction_id ) ) ) {
                my $non_bonded_potential_energy = $non_bonded_potential->(
                    $parameters,
                    $pseudo_atom_site->{$pseudo_atom_id},
                    $atom_site->{$interaction_id},
                    \%options
                );
                $potential_energy = $non_bonded_potential_energy;
                $potential_sum += $potential_energy;

                print info(
                    { message => 'DDE non-bonded energy between ' .
                          unique_residue_key( $pseudo_atom_site->{$pseudo_atom_id} ) . ' ' .
                          $pseudo_atom_site->{$pseudo_atom_id}{'label_atom_id'} . ' and ' .
                          unique_residue_key( $atom_site->{$interaction_id} ) . ' ' .
                          $atom_site->{$interaction_id}{'label_atom_id'} . ': ' .
                          $non_bonded_potential_energy . "\n",
                      program => $options->{'program_called_by'} }
                ) if $verbose && $verbosity_level > 3;

                last if $potential_energy > $energy_cutoff;
            }
        }

        print info(
            { message => $i + 1 . ' DDE rotamer energy sum: ' . $potential_sum . "\n",
              program => $options->{'program_called_by'} }
        ) if $verbose && $verbosity_level > 3;

        if( $verbose && $verbosity_level > 3 ) {
            atom_site_to_pdbx( { %{ $pseudo_atom_site }, %{ $interaction_site } } );
        }

        # Writes allowed bond parameters to @next_allowed_bond_parameters that
        # will be passed to more global @allowed_bond_parameters. Checks the
        # last calculated potential. If potential was greater
        # than the cutoff, then calculation was halted, but the
        # value remained.
        if( $potential_energy <= $energy_cutoff ) {
            push @allowed_bond_parameters, $bond_parameter_values;
            push @allowed_energies, [ $energies + $potential_sum ];
        }
    }

    return [ \@allowed_bond_parameters, \@allowed_energies ];
}

#
# Calculates full atom energy by including even the atoms of the current rotamer.
# Input:
#     $args->{atom_site} - atom site data structure (see PDBxParser.pm);
#     $args->{residue_unique_keys} - array of unique residue keys
#     (see PDBxParser::unique_residue_key);
#     $args->{bond_parameters} - user defined bond parameters;
#     $args->{interaction_site} - atom data structure that is included into
#     energy calculations;
#     $args->{angles} - angle data structure by which rotation is made.
#     $args->{non_bonded_potential} - reference to the potential function that is
#     used for calculating energy of non-bonded atoms;
#     $args->{parameters} - parameters that are passed to interaction function;
#     $array_blocks - an array of arrays that contain suggested rotamer angles.
# Output:
#     @allowed_angles - list of groups of allowed angles.
#     Ex.: ( [ 0.00, 3.14 ], [ 3.14, 6.28 ] );
#     @energy_sums - list of energy sums of the all atoms in the residue after
#     bond is rotated according to @allowed_angles.
#     Ex.: ( [ -45.02 ], [ -15.00 ] ).
#

sub calc_full_atom_energy
{
    my ( $args, $array_blocks ) = @_;

    my ( $parameters, $atom_site, $residue_unique_keys, $bond_parameter_names,
         $interaction_site, $energy_threshold, $non_bonded_potential,
         $bonded_potential, $rmsd, $options ) = (
        $args->{'parameters'},
        $args->{'atom_site'},
        $args->{'residue_unique_keys'},
        $args->{'bond_parameter_names'},
        $args->{'interaction_site'},
        $args->{'energy_threshold'},
        $args->{'non_bonded_potential'},
        $args->{'bonded_potential'},
        $args->{'rmsd'},
        $args->{'options'},
    );

    my ( $verbose, $verbosity_level ) = (
        $options->{'verbose'},
        $options->{'verbosity_level'},
    );

    $verbose //= 0;
    $verbosity_level //= 1;
    $energy_threshold //= {
        'atom' => $parameters->{'_[local]_force_field'}{'cutoff_atom'},
        'hetatom' => $parameters->{'_[local]_force_field'}{'cutoff_atom'}
    };

    my $interaction_atom_names = $parameters->{'_[local]_interaction_atom_names'};

    my $residue_site = {
        map { %{ filter_by_unique_residue_key( $atom_site, $_, 1 ) } }
           @{ $residue_unique_keys }
    };

    # Checks for inter-atom interactions and determines if energies
    # comply with cutoffs.
    my @checkable_angles = @{ $array_blocks->[0] };
    my @allowed_angles;
    my @energy_sums;
    my @rmsd_averages;

    print info(
        { message => 'checkable rotamer count: ' . scalar( @checkable_angles ) . "\n",
          program => $options->{'program_called_by'} }
    ) if $verbose && $verbosity_level > 0;

  ALLOWED_ANGLES:
    for( my $i = 0; $i <= $#checkable_angles; $i++ ) {
        my %rotamer_site = %{ $residue_site };
        my %angles =
            map { ( $bond_parameter_names->[$_] => $checkable_angles[$i][$_] ) }
                ( 0..$#{ $checkable_angles[$i] } );
        for my $residue_unique_key ( @{ $residue_unique_keys } ) {
            replace_with_rotamer( $parameters,
                                  \%rotamer_site,
                                  $residue_unique_key,
                                  \%angles );
        }

        if( $verbose && $verbosity_level > 2 ) {
            for my $bond_parameter_name ( sort keys %angles ) {
                print info(
                    { message => 'bond parameter values: ' . $bond_parameter_name .
                          ' = ' . $angles{$bond_parameter_name} . "\n",
                      program => $options->{'program_called_by'} } );
            }
        }

        my @rotamer_atom_ids =
            sort keys %{ filter_new( \%rotamer_site,
                                 { 'exclude' =>
                                   { 'label_atom_id' =>
                                         $interaction_atom_names } } ) };

        # HACK: make sure that $interaction_site atom ids are updated by
        # %rotamer_site.
        my %rotamer_interaction_site = ( %{ $interaction_site }, %rotamer_site );
        $options->{'atom_site'} = \%rotamer_interaction_site;

        my $rotamer_energy_sum = 0;
        for my $rotamer_atom_id ( @rotamer_atom_ids ) {
            my $rotamer_atom_name =
                $rotamer_interaction_site{$rotamer_atom_id}{'label_atom_id'};
            my $residue_unique_key =
                unique_residue_key( $rotamer_interaction_site{$rotamer_atom_id} );

            print info(
                { message => 'accumulated energy sum of: ' . $rotamer_energy_sum . "\n",
                  program => $options->{'program_called_by'} }
            ) if $verbose && $verbosity_level > 1;

            # Calculation of potential energy of bonded atoms.
            if( defined $bonded_potential ) {
                my $bonded_rotamer_energy = $bonded_potential->(
                    $parameters,
                    $rotamer_interaction_site{$rotamer_atom_id},
                    $options
                );
                $rotamer_energy_sum += $bonded_rotamer_energy;

                print info(
                    { message => 'bonded atom energy of ' .
                          $residue_unique_key . ' ' . $rotamer_atom_name . ': ' .
                          $bonded_rotamer_energy . "\n",
                      program => $options->{'program_called_by'} }
                ) if $verbose && $verbosity_level > 1;
            }

            for my $neighbour_atom_id ( sort keys %rotamer_interaction_site ) {
                my $neighbour_atom_name =
                    $rotamer_interaction_site{$neighbour_atom_id}{'label_atom_id'};
                my $neighbour_residue_unique_key =
                    unique_residue_key( $rotamer_interaction_site{$neighbour_atom_id} );

                my $energy_cutoff =
                    ( $rotamer_interaction_site{$rotamer_atom_id}{'group_PDB'} eq 'HETATM' ||
                      $rotamer_interaction_site{$neighbour_atom_id}{'group_PDB'} eq 'HETATM' ) ?
                    $energy_threshold->{'hetatom'} :
                    $energy_threshold->{'atom'};

                my $rotamer_atom_energy = 0;
                if( ( $rotamer_atom_id ne $neighbour_atom_id ) &&
                    ( ! is_neighbour( \%rotamer_interaction_site,
                                      $rotamer_atom_id,
                                      $neighbour_atom_id ) ) &&
                    ( ! is_second_neighbour( \%rotamer_interaction_site,
                                             $rotamer_atom_id,
                                             $neighbour_atom_id ) ) ){

                    my $non_bonded_rotamer_energy =
                        $non_bonded_potential->(
                            $parameters,
                            $rotamer_interaction_site{$rotamer_atom_id},
                            $rotamer_interaction_site{$neighbour_atom_id},
                            $options );
                    $rotamer_atom_energy += $non_bonded_rotamer_energy;

                    print info(
                        { message => 'non-bonded energy between ' .
                              $residue_unique_key . ' ' . $rotamer_atom_name . ' and ' .
                              $neighbour_residue_unique_key . ' ' . $neighbour_atom_name . ': ' .
                              $non_bonded_rotamer_energy . "\n",
                          program => $options->{'program_called_by'} }
                    ) if $verbose && $verbosity_level > 1;

                    next ALLOWED_ANGLES
                        if $rotamer_atom_energy > $energy_cutoff;

                    $rotamer_energy_sum += $rotamer_atom_energy;
                }
            }
        }

        push @allowed_angles, $checkable_angles[$i];
        push @energy_sums, $rotamer_energy_sum;

        print info(
            { message => $i + 1 . ' rotamer energy sum: ' . $rotamer_energy_sum . "\n",
              program => $options->{'program_called_by'} }
        ) if $verbose && $verbosity_level > 0;

        if( $verbose && $verbosity_level > 2 ) {
            atom_site_to_pdbx( \%rotamer_interaction_site );
        }

        if( defined $rmsd ) {
            push @rmsd_averages,
                map { [ $_->{'value'} ] }
                   @{ rmsd_sidechains( $parameters, $residue_site,\%rotamer_site,
                                       { 'average' => 1 } ) };
        }
    }

    print info(
        { message => 'kept rotamer count: ' . scalar( @allowed_angles ) . "\n",
          program => $options->{'program_called_by'} }
    ) if $verbose && $verbosity_level > 0;

    return [ \@allowed_angles, \@energy_sums, \@rmsd_averages ] ;
}

#
# Calculates lowest possible energy state that atom would have if it interacted
# with all surrounding atoms with best possible distances. Although, it is
# very unrealistic for atom to be in such state, but very useful when using in
# determining energy cutoff value for dead-end elimination algorithm.
# Input:
#     $atom_i - atom;
#     $surrounding_atoms - list of surrounding atoms;
#     $non_bonded_potential - reference to the potential function that is used for
#     calculating energy of non-bonded atoms;
#     $bonded_potential - reference to the potential function that is used for
#     calculating energy of bonded atoms;
#     $parameters - potential function parameters.
# Output:
#     $lowest_energy_sum - energy value.
#

# FIXME: add bonded potential.
sub lowest_energy_state
{
    my ( $parameters, $atom_i, $surrounding_atoms, $non_bonded_potential,
         $options ) = @_;

    $options //= {};

    my $lowest_energy_sum = 0;
    for my $atom_j ( @{ $surrounding_atoms } ) {
        $lowest_energy_sum +=
            $non_bonded_potential->( $parameters, $atom_i, $atom_j,
                                   { %{ $options }, ( 'is_optimal' => 1 ) } );
    }

    return $lowest_energy_sum;
}

#
# Transforms residue bonds by specified bond parameters.
# Input:
#     $atom_site - atom site data structure (see PDBxParser.pm);
#     $residue_unique_key - unique residue key
#     (see PDBxParser::unique_residue_key);
#     $bond_parameter_values - name and value of bond parameters in hash form.
# Output:
#     changes coordinates of selected residue due to bond transformations.
#

sub replace_with_rotamer
{
    my ( $parameters, $atom_site, $residue_unique_key,
         $bond_parameter_values ) = @_;

    my ( undef, undef, undef, $alt_group_id ) = split /,/, $residue_unique_key;
    my $residue_site =
        generate_rotamer( { 'parameters' => $parameters,
                            'atom_site' => $atom_site,
                            'bond_parameter_values' =>
                                { $residue_unique_key =>
                                      $bond_parameter_values  },
                            # HACK: $keep_origin_alt_id should be used.
                            'alt_group_id' => 'X' } );

    for my $residue_atom_id ( keys %{ $residue_site } ) {
        my $residue_origin_atom_id =
            $residue_site->{$residue_atom_id}{'origin_atom_id'};
        $residue_site->{$residue_atom_id}{'id'} = $residue_origin_atom_id;
        $residue_site->{$residue_atom_id}{'label_alt_id'} = $alt_group_id;
        $residue_site->{$residue_atom_id}{'connections'} =
            $atom_site->{$residue_origin_atom_id}{'connections'};
        $atom_site->{$residue_origin_atom_id} =
            $residue_site->{$residue_atom_id};
    }

    return;
}

#
# Quickly determines if the
# Input:
#     $bond_parameters - bond parameter data structure;
#     $bond_parameter_type - bond parameter type;
# Output:
#     if the bond parameter is present or not.
#

sub is_bond_parameter_present
{
    my ( $bond_parameters, $bond_parameter_type ) = @_;
    for my $residue_name ( keys %{ $bond_parameters } ) {
        for my $bond_parameter_name ( keys %{ $bond_parameters->{$residue_name} } ) {
            if( $bond_parameters->{$residue_name}{$bond_parameter_name}{'type'} eq
                $bond_parameter_type ) {
                return 1 if exists $bond_parameters->{$residue_name};
            }
        }
    }
    return 0;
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
                       @{ sample_bond_parameters(
                              [ [ 0, 2 * $pi ] ],
                              $bond_parameter_count,
                              1,
                              ( $bond_parameter_type eq 'dihedral_angle' ? 0 : 1 )
                              ) } ] };
    }

#
# Checks pairwise energies between rotamer and interaction site.
# Input:
#     $parameters - general parameters (see Parameters.pm);
#     $rotamer_site - atom site data structure (see PDBxParser) for the rotamer;
#     $interaction_site - atom site data structure (see PDBxParser) for the
#     rotamer-interacting atoms;
#     $non_bonded_potential - non-bonded potential.
# Output:
#     $rotamer_energy_sum - sum of rotamer energies between interacting atoms.
#

sub pairwise_rotamer_energy
{
    # NOTE: bonded potential could be added for disulfide bridge.
    my ( $parameters, $rotamer_site, $interaction_site,
         $non_bonded_potential ) = @_;

    my $energy_cutoff_atom =
        $parameters->{'_[local]_force_field'}{'cutoff_atom'};
    my $interaction_atom_names =
        $parameters->{'_[local]_interaction_atom_names'};

    my @rotamer_atom_ids =
        sort keys %{ filter_new( $rotamer_site,
                                 { 'exclude' =>
                                   { 'label_atom_id' =>
                                         $interaction_atom_names } } ) };
    # TODO: because 'HETATM' are excluded from interacting atom group, it has
    # to be checked if pairwise interactions are not calculated twice.
    my @interaction_atom_ids =
        sort keys %{ filter_new( $interaction_site,
                                 { 'exclude' =>
                                   { 'group_PDB' => [ 'HETATM' ],
                                     'label_atom_id' =>
                                         $interaction_atom_names } } ) };
    my %interaction_atom_ids = map { $_ => 1 } @interaction_atom_ids;

    my %rotamer_interaction_site = (
        %{ $rotamer_site },
        ( map { ( $_ => $interaction_site->{$_} ) }
          grep { exists $interaction_atom_ids{$_} }
          keys %{ $interaction_site } )
    );

    my $rotamer_energy_sum = 0;
    for my $rotamer_atom_id ( @rotamer_atom_ids ) {
        for my $neighbour_atom_id ( @interaction_atom_ids ) {
            if( ( $rotamer_atom_id ne $neighbour_atom_id ) &&
                ( ! is_neighbour( \%rotamer_interaction_site,
                                  $rotamer_atom_id,
                                  $neighbour_atom_id ) ) &&
                ( ! is_second_neighbour( \%rotamer_interaction_site,
                                         $rotamer_atom_id,
                                         $neighbour_atom_id ) ) ){
                $rotamer_energy_sum +=
                    $non_bonded_potential->(
                        $parameters,
                        $rotamer_interaction_site{$rotamer_atom_id},
                        $rotamer_interaction_site{$neighbour_atom_id},
                        { 'atom_site' => \%rotamer_interaction_site }
                    );
            }
        }
    }

    return $rotamer_energy_sum;
}

1;
