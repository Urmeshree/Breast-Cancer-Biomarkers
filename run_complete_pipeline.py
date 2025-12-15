#!/usr/bin/env python3
"""
MASTER SCRIPT: Run Complete Bioinformatics Pipeline
Execute all analysis steps in sequence
"""

import subprocess
import os
import sys
from datetime import datetime


def run_script(script_path, script_name):
    """Run a Python script and handle errors"""
    print("\n" + "="*70)
    print(f"RUNNING: {script_name}")
    print("="*70)
    
    try:
        result = subprocess.run(
            ['python', script_path],
            capture_output=False,
            text=True,
            check=True
        )
        print(f"\n✓ {script_name} completed successfully!")
        return True
    except subprocess.CalledProcessError as e:
        print(f"\n✗ Error in {script_name}")
        print(f"Error details: {e}")
        return False


def main():
    """Execute complete pipeline"""
    start_time = datetime.now()
    
    print("\n" + "="*70)
    print("BREAST CANCER BIOMARKERS - COMPLETE BIOINFORMATICS PIPELINE")
    print("="*70)
    print(f"\nStarting pipeline execution at: {start_time.strftime('%Y-%m-%d %H:%M:%S')}")
    print("\nThis will execute all analysis steps in sequence...")
    print("="*70)
    
    # Use current directory (works everywhere)
    project_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(project_dir)
    print(f"\nWorking directory: {os.getcwd()}")
    
    # Define scripts to run (WITHOUT presentation)
    scripts = [
        ('scripts/01_data_acquisition.py', 'Data Acquisition'),
        ('scripts/02_preprocessing.py', 'Data Preprocessing'),
        ('scripts/03_differential_expression.py', 'Differential Expression Analysis'),
        ('scripts/04_ppi_network.py', 'PPI Network Analysis'),
        ('scripts/07_visualization.py', 'Visualization'),
    ]
    
    # Track results
    results = []
    
    # Run each script
    for script_path, script_name in scripts:
        success = run_script(script_path, script_name)
        results.append((script_name, success))
        
        if not success:
            print(f"\n⚠ Warning: {script_name} encountered errors")
            response = input("Continue with next step? (y/n): ")
            if response.lower() != 'y':
                print("\nPipeline execution stopped by user.")
                sys.exit(1)
    
    # Calculate execution time
    end_time = datetime.now()
    duration = end_time - start_time
    
    # Print results
    print("\n" + "="*70)
    print("EXECUTION RESULTS")
    print("="*70)
    for script_name, success in results:
        status = "✓ SUCCESS" if success else "✗ FAILED"
        print(f"{script_name:.<50} {status}")
    
    print(f"\nTotal execution time: {duration}")
    print("\n" + "="*70)
    print("✓ PIPELINE COMPLETE!")
    print("="*70 + "\n")


if __name__ == "__main__":
    main()
