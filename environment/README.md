# Software environment

The archived results were produced with multiple scientific software packages. Exact versions and settings available from the study records are summarized in ../data/source_data/key_parameters.tsv, ../data/source_data/GNINA/run.json, and analysis-specific metadata files.

The included structural replay uses RDKit. Model-metric summaries use NumPy and pandas. Plotting and coordinate-analysis scripts may additionally require SciPy and Matplotlib. Full training and molecular simulations require additional software, model assets, force-field parameters, and inputs that are not redistributed here.

Use a separate environment for each workflow and record installed versions when reproducing a result. This repository does not provide a single lockfile because the archived analyses span distinct software stacks and not every original dependency set was recorded as a complete, portable environment.

