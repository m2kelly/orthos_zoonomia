species_list=("homo_sapiens" "gallus_gallus" "sus_scrofa" "panthera_pardus" "dasypus_novemcinctus" "taeniopygia_guttata" "callithrix_jacchus")

#species_list=("homo_sapiens" "procavia_capensis" "capra_hircus" "phascolarctos_cinereus" "ursus_maritimus" "panthera_tigris_altaica" "ovis_aries")
#species_list=("homo_sapiens" "mus_musculus" "panthera_leo" "oryctolagus_cuniculus" "rattus_norvegicus" "canis_lupus_familiaris")
#species_list=("homo_sapiens" "pan_troglodytes" "balaenoptera_musculus" "equus_caballus" "loxodonta_africana" "gorilla_gorilla")
#temporarily remove "mus_spretus" because not working right in extracting sequences

# Run parallel execution of the Python script
parallel -j7 python3 /home/maria/target_size_mammals_gene_orthogs/scripts/1_calc_possible_muts_target.py ::: "${species_list[@]}"
