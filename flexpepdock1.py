#!/usr/bin/env python3
"""
Fixed FlexPepDock redocking using PyRosetta - avoiding PackRotamersMover issues
"""

import pyrosetta
from pyrosetta import *
from pyrosetta.rosetta import *
import argparse
import os

class PyRosettaFlexPepDock:
    def __init__(self):
        """Initialize PyRosetta with appropriate options"""
        
        # Initialize PyRosetta with FlexPepDock options
        init_options = [
            '-ex1',
            '-ex2aro', 
            '-use_input_sc'
        ]
        
        pyrosetta.init(extra_options=' '.join(init_options))
        print("PyRosetta initialized successfully!")
        
        # Set up score function
        self.score_function = get_fa_scorefxn()
        print("Score function loaded")
    
    def load_structures(self, receptor_pdb, peptide_pdb):
        """Load receptor and peptide structures"""
        
        print(f"Loading receptor: {receptor_pdb}")
        self.receptor = pose_from_pdb(receptor_pdb)
        
        print(f"Loading peptide: {peptide_pdb}")
        self.peptide = pose_from_pdb(peptide_pdb)
        
        print(f"Receptor residues: {self.receptor.total_residue()}")
        print(f"Peptide residues: {self.peptide.total_residue()}")
        
        return self.receptor, self.peptide
    
    def create_complex(self, receptor, peptide, receptor_chain='A', peptide_chain='B'):
        """Combine receptor and peptide into a complex"""
        
        print("Creating receptor-peptide complex...")
        
        # Create a new pose for the complex
        complex_pose = Pose()
        
        # Add receptor
        complex_pose.assign(receptor)
        
        # Add peptide
        complex_pose.append_pose_by_jump(peptide, 1)  # Connect via jump
        
        # Set chain IDs if pdb_info exists
        if complex_pose.pdb_info():
            for i in range(1, receptor.total_residue() + 1):
                complex_pose.pdb_info().chain(i, receptor_chain)
            
            for i in range(receptor.total_residue() + 1, complex_pose.total_residue() + 1):
                complex_pose.pdb_info().chain(i, peptide_chain)
        
        print(f"Complex created with {complex_pose.total_residue()} residues")
        return complex_pose
    
    def setup_movemap(self, complex_pose, receptor_residues, peptide_start, peptide_end):
        """Set up movement map for FlexPepDock"""
        
        from pyrosetta.rosetta.core.kinematics import MoveMap
        
        movemap = MoveMap()
        
        # Keep receptor backbone fixed, allow side chains to move
        for i in range(1, receptor_residues + 1):
            movemap.set_bb(i, False)
            movemap.set_chi(i, True)
        
        # Allow peptide full flexibility
        for i in range(peptide_start, peptide_end + 1):
            movemap.set_bb(i, True)
            movemap.set_chi(i, True)
        
        # Allow jumps (rigid body movement)
        movemap.set_jump(1, True)
        
        return movemap
    
    def run_flexpepdock_refinement(self, complex_pose, n_structs=100):
        """Run FlexPepDock refinement protocol using robust methods"""
        
        receptor_residues = self.receptor.total_residue()
        peptide_start = receptor_residues + 1
        peptide_end = complex_pose.total_residue()
        
        print(f"Receptor residues: 1-{receptor_residues}")
        print(f"Peptide residues: {peptide_start}-{peptide_end}")
        
        # Set up movemap
        movemap = self.setup_movemap(complex_pose, receptor_residues, peptide_start, peptide_end)
        
        # Import necessary movers - avoiding problematic PackRotamersMover
        from pyrosetta.rosetta.protocols.moves import MonteCarlo
        from pyrosetta.rosetta.protocols.minimization_packing import MinMover
        from pyrosetta.rosetta.protocols.rigid import RigidBodyPerturbMover
        from pyrosetta.rosetta.protocols.simple_moves import SmallMover, ShearMover
        from pyrosetta.rosetta.protocols.simple_moves import SwitchResidueTypeSetMover
        
        # Set up minimizer
        min_mover = MinMover()
        min_mover.movemap(movemap)
        min_mover.score_function(self.score_function)
        
        # Set up rigid body mover for peptide docking
        rb_mover = RigidBodyPerturbMover(1, 5.0, 2.0)  # jump_num, rot_mag, trans_mag
        
        # Set up backbone movers for peptide flexibility
        small_mover = SmallMover(movemap, 1.0, 1)
        shear_mover = ShearMover(movemap, 1.0, 1)
        
        # Restrict movers to peptide region only
        small_mover.set_preserve_detailed_balance(True)
        shear_mover.set_preserve_detailed_balance(True)
        
        results = []
        
        print(f"Running FlexPepDock refinement for {n_structs} structures...")
        
        for i in range(n_structs):
            if (i + 1) % 10 == 0:
                print(f"Structure {i + 1}/{n_structs}")
            
            # Create a copy of the pose
            working_pose = Pose(complex_pose)
            
            try:
                # Set up Monte Carlo with this pose
                mc = MonteCarlo(working_pose, self.score_function, 2.0)
                
                # FlexPepDock-like protocol - simplified to avoid packing issues
                for cycle in range(100):  # 100 Monte Carlo cycles
                    
                    # Apply different types of moves
                    move_type = cycle % 6
                    
                    if move_type == 0:
                        # Rigid body perturbation
                        rb_mover.apply(working_pose)
                    elif move_type == 1:
                        # Small backbone moves
                        small_mover.apply(working_pose)
                    elif move_type == 2:
                        # Shear moves
                        shear_mover.apply(working_pose)
                    elif move_type == 3:
                        # Minimize
                        min_mover.apply(working_pose)
                    elif move_type == 4:
                        # Combined rigid body + small move
                        rb_mover.apply(working_pose)
                        small_mover.apply(working_pose)
                    else:
                        # Just minimize
                        min_mover.apply(working_pose)
                    
                    # Monte Carlo acceptance
                    mc.boltzmann(working_pose)
                
                # Final minimization
                min_mover.apply(working_pose)
                final_pose = mc.lowest_score_pose()
                
                # Score the result
                score = self.score_function(final_pose)
                
                # Calculate interface score
                interface_score = self.calculate_interface_score(final_pose, receptor_residues)
                
                results.append({
                    'structure': i + 1,
                    'total_score': score,
                    'interface_score': interface_score,
                    'pose': Pose(final_pose)
                })
                
            except Exception as e:
                print(f"Error in structure {i + 1}: {e}")
                continue
        
        print(f"Successfully generated {len(results)} structures")
        return results
    
    def calculate_interface_score(self, complex_pose, receptor_residues):
        """Calculate interface score using a simpler method"""
        
        try:
            # Simple interface score calculation
            # Score the complex
            complex_score = self.score_function(complex_pose)
            
            # Create separated poses and score them
            receptor_alone = Pose()
            peptide_alone = Pose()
            
            # Extract receptor
            for i in range(1, receptor_residues + 1):
                receptor_alone.append_residue_by_bond(complex_pose.residue(i))
            
            # Extract peptide  
            for i in range(receptor_residues + 1, complex_pose.total_residue() + 1):
                peptide_alone.append_residue_by_bond(complex_pose.residue(i))
            
            # Score separated components
            receptor_score = self.score_function(receptor_alone)
            peptide_score = self.score_function(peptide_alone)
            
            # Interface score = complex - (receptor + peptide)
            interface_score = complex_score - (receptor_score + peptide_score)
            
            return interface_score
            
        except Exception as e:
            print(f"Warning: Could not calculate interface score: {e}")
            return 0.0
    
    def save_results(self, results, output_prefix="flexpepdock_result"):
        """Save results to PDB files and score file"""
        
        # Sort by total score
        results.sort(key=lambda x: x['total_score'])
        
        # Save score file
        with open(f"{output_prefix}_scores.sc", 'w') as f:
            f.write("SCORE: structure total_score interface_score description\n")
            for result in results:
                f.write(f"SCORE: {result['structure']:4d} {result['total_score']:8.3f} "
                       f"{result['interface_score']:8.3f} {output_prefix}_{result['structure']:04d}\n")
        
        # Save top 10 structures
        num_to_save = min(10, len(results))
        for i in range(num_to_save):
            filename = f"{output_prefix}_top_{i+1:02d}.pdb"
            results[i]['pose'].dump_pdb(filename)
            print(f"Saved {filename} (score: {results[i]['total_score']:.3f})")
        
        print(f"Results saved. Best score: {results[0]['total_score']:.3f}")
        return results

def main():
    parser = argparse.ArgumentParser(description='PyRosetta FlexPepDock Redocking')
    parser.add_argument('--receptor', required=True, help='Receptor PDB file')
    parser.add_argument('--peptide', required=True, help='Peptide PDB file')
    parser.add_argument('--nstruct', type=int, default=50, help='Number of structures (default: 50)')
    parser.add_argument('--output', default='redocking', help='Output prefix')
    
    args = parser.parse_args()
    
    # Check files exist
    if not os.path.exists(args.receptor):
        print(f"Error: Receptor file {args.receptor} not found")
        return
    
    if not os.path.exists(args.peptide):
        print(f"Error: Peptide file {args.peptide} not found")
        return
    
    try:
        # Initialize FlexPepDock
        flexpepdock = PyRosettaFlexPepDock()
        
        # Load structures
        receptor, peptide = flexpepdock.load_structures(args.receptor, args.peptide)
        
        # Create complex
        complex_pose = flexpepdock.create_complex(receptor, peptide)
        
        # Save initial complex
        complex_pose.dump_pdb(f"{args.output}_initial_complex.pdb")
        print(f"Initial complex saved as {args.output}_initial_complex.pdb")
        
        # Run FlexPepDock
        results = flexpepdock.run_flexpepdock_refinement(complex_pose, args.nstruct)
        
        if results:
            # Save results
            flexpepdock.save_results(results, args.output)
            print("FlexPepDock redocking completed successfully!")
        else:
            print("No successful structures generated")
            
    except Exception as e:
        print(f"Error during execution: {e}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    main()