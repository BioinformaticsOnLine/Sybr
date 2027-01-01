# Deschrambler module

# Deschrambler rules (only if enabled)
if should_run_rule("Ancestor_seq_reconstruction"):
    rule run_deschrambler:
        input:
            reorg_done = f"{OUTPUT_DIR}/data/{REFERENCE}/reorganized.done",
            tree_file = config["deschrambler"]["tree_file"],
            species_file = config["deschrambler"]["species_file"],
            makefile_sfs = os.path.join(workflow.basedir, config["deschrambler"]["pipeline_tool_dir"], "Makefile.SFs"),
            deschrambler_script = os.path.join(workflow.basedir, config["deschrambler"]["pipeline_tool_dir"], "DESCHRAMBLER.pl")
        output:
            f"{OUTPUT_DIR}/deschrambler.done"
        params:
            output_dir = OUTPUT_DIR,
            reference = REFERENCE,
            pipeline_tool_dir = os.path.join(workflow.basedir, config["deschrambler"]["pipeline_tool_dir"]),
            data_dir = f"{OUTPUT_DIR}/data",
            species_file = config["deschrambler"]["species_file"],
            tree_file = config["deschrambler"]["tree_file"],
            apcf_dir = APCF_DIR,
            resolution = DESCHRAMBLER_RESOLUTION
        resources:
            mem_mb=16000,
            time_min=120
        shell:
            """
            echo -e "\e[33;1mStarting ancestral sequence reconstruction using DESCHRAMBLER\e[0m" >&2
            
            # Change to the main output directory
            cd {params.output_dir}
            
            echo -e "\e[33;1mCreating configuration files for DESCHRAMBLER\e[0m" >&2
            
            # Read species information from file
            SPECIES_INFO=$(cat {params.species_file})
            
            # Create config.SFs file
            cat > config.SFs << EOF
# path of a net files 
>netdir
{params.data_dir}

# path of a chain files 
>chaindir
{params.data_dir}

# species-name tag1 tag2
# tag1 (0: ref-species, 1: descendants, 2: outgroup)
# tag2 (1: chromosome assembly, 0: others)
>species
$SPECIES_INFO

# block resolution (bp): DO NOT CHANGE
>resolution
<resolutionwillbechanged>
EOF

            echo -e "\e[32;1m✓\e[0m Created config.SFs file" >&2

            # Create params.txt file
            cat > params.txt << EOF
# Reference species
REFSPC={params.reference}

# Output directory
OUTPUTDIR={params.apcf_dir}

# Block resolution (bp)
RESOLUTION={params.resolution}

# Newick tree file
TREEFILE=tree.txt

# Minimum adjacency scores
MINADJSCR=0.0001

# Config and make files for syntenic fragment construction
CONFIGSFSFILE=config.SFs
MAKESFSFILE=Makefile.SFs
EOF

            echo -e "\e[32;1m✓\e[0m Created params.txt file" >&2

            # Copy tree file
            cp {params.tree_file} tree.txt
            echo -e "\e[32;1m✓\e[0m Copied tree file: $(basename {params.tree_file})" >&2
            
            # Copy Makefile.SFs from pipeline tools directory
            cp {input.makefile_sfs} .
            echo -e "\e[32;1m✓\e[0m Copied Makefile.SFs" >&2
            
            # Debug: Check if files exist
            echo -e "\e[33;1mVerifying input files in output directory:\e[0m" >&2
            echo "Files in {params.output_dir}:" >&2
            ls -la >&2
            
            # Run DESCHRAMBLER from pipeline tools directory
            echo -e "\e[33;1mRunning DESCHRAMBLER for ancestral sequence reconstruction...\e[0m" >&2
            echo -e "\e[33;1mThis may take several minutes...\e[0m" >&2
            
            perl {input.deschrambler_script} params.txt
            
            DESCHRAMBLER_EXIT_CODE=$?
            
            # After DESCHRAMBLER completes, check that its output directory was created
            if [ $DESCHRAMBLER_EXIT_CODE -eq 0 ] && [ -d "{params.apcf_dir}" ]; then
                echo -e "\e[32;1m✔\e[0m \e[33;1mCompleted\e[0m ancestral sequence reconstruction using DESCHRAMBLER" >&2
                echo -e "\e[32;1m✓\e[0m {params.apcf_dir} directory created successfully" >&2
            else
                echo -e "\e[31;1m✗\e[0m \e[33;1mFailed ancestral sequence reconstruction using DESCHRAMBLER\e[0m" >&2
                if [ ! -d "{params.apcf_dir}" ]; then
                    echo -e "\e[31;1m✗\e[0m {params.apcf_dir} directory was not created" >&2
                fi
                echo -e "\e[31;1m✗\e[0m DESCHRAMBLER exited with code: $DESCHRAMBLER_EXIT_CODE" >&2
                exit 1
            fi

            # DESCHRAMBLER's internal `make` steps do not propagate their exit
            # status, so a broken config (e.g. species names that don't match
            # the chain/net directory names) can "succeed" while writing only
            # an empty ">ANCESTOR" header with zero blocks. Catch that here.
            APCF_FILE="{params.apcf_dir}/Ancestor.APCF"
            if [ ! -s "$APCF_FILE" ] || [ "$(wc -l < "$APCF_FILE")" -le 1 ]; then
                echo -e "\e[31;1m✗\e[0m Ancestor.APCF was created but contains no blocks (only a header, or empty)." >&2
                echo -e "\e[31;1m✗\e[0m Possible causes:" >&2
                echo -e "    1. Species names in species_info.txt / tree.txt don't match the per-species directories under {params.data_dir}/{params.reference}/ (use 'vaga', not 'Adineta_vaga.fa')." >&2
                echo -e "    2. No block of at least {params.resolution} bp is conserved down to the ancestor marked '@' in tree.txt:" >&2
                echo -e "       see {params.apcf_dir}/SFs/_Conserved.Segments (candidates) vs Conserved.Segments (kept)." >&2
                echo -e "       For small genomes (e.g. yeasts) lower deschrambler.resolution in run_sybr_config.yaml (e.g. 50000 or 20000)," >&2
                echo -e "       and/or put '@' on a shallower node of the tree (an ancestor of fewer, closer species)." >&2
                exit 1
            fi
            
            # Mark completion
            touch {output}
            echo -e "\e[32;1m✓\e[0m Created completion marker: $(basename {output})" >&2
            """
