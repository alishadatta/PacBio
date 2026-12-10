#Disables diploid bubble popping and cuts centromere repeat overlap time significantly
sed -i 's/hifiasm -o/hifiasm -l0 -o/g' run_assembly.sh
sbatch run_assembly.sh
