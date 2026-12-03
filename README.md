# ProteoMAP-gen: Molecular generation and corona-informed lipid prioritization

ProteoMAP-gen is a molecular generation and prioritization framework adapted from the graph-based variational autoencoder (VAE) introduced in Multi-Objective Molecule Generation using Interpretable Substructures (Wengong Jin et al., ICML 2020). The framework integrates iterative VAE fine-tuning with protein corona-informed checkpoint evaluation and candidate prioritization to facilitate the discovery of ionizable lipids for LNP-mediated delivery.

## Figures 3–4 review materials

Figure 3 covers mRNA transfection potency and MRC2. Figure 4 covers in vivo liver, spleen, and lung targeting. The review script recalculates correlations and redraws selected panels from fixed observations and archived scores.

- [Panel index and reproduction guide](figure-review/README.md) describes the materials available for each panel and the remaining source-data gaps.
- [Reproduction script](figure-review/reproduce.py) regenerates the supported figures and statistics. [Setup and run commands](figure-review/README.md#recalculate-and-redraw)
- Source tables cover [plot points](figure-review/plot_points.csv), [model benchmarks](figure-review/model_benchmarks.csv), [reported metrics](figure-review/reported_metrics.csv), and [MRC2 network edges](figure-review/mrc2_edges.csv).

## Key characteristics

- Iterative fine-tuning of a ChEMBL-pretrained graph-based VAE using 3,204 LNP-derived structural inputs.
- Protein corona-informed targeting prediction integrating Mordred molecular descriptors and similarity-transferred protein corona features.
- Evaluation of model checkpoints based on predicted targeting scores of generated molecular populations.
- Stochastic molecular generation using the selected model checkpoint.
- Prioritization of generated lipid candidates using a fixed protein corona-informed targeting predictor.

## Environment Setup
1. Install Miniconda or Anaconda if not already installed.
2. Create the conda environment:
   ```bash
   conda env create -f env.yml
   ```
3. Activate the environment:
   ```bash
   conda activate proteomap
   ```

## Files
- `train.py`: 	Iterative VAE fine-tuning and corona-informed checkpoint evaluation.
- `generate.py`: Generate molecules from proteomaps using trained model.
- `fuseprop/`: Core model components (GNN, dataset, etc.).
- `scripts/`: Evaluation and utility scripts.
- `data/`: Proteomap and dataset files.
- `ckpt/`: Model checkpoints.
- `env.yml`: Conda environment configuration.
- `model_description.md`: Detailed model description for publication.

## Usage
1. Fine-tune: `python train.py --init_model ckpt/chembl-h400beta0.3/model.20 --save_dir ckpt/lnp_new/ --epoch 40 --proteomap data/lnp/lnp_converted.txt --prop target_efficiency`
2. Generate: `python generate.py --model ckpt/lnp_new/model_best.pt --num_decode 100`
   (If model_best.pt contains proteomaps, --proteomap can be omitted)
3. Expected output of Demo can be found in ckpt/lipid_new/

## Controlling Molecule Generation Quantity
- `--num_decode`: Number of decoding attempts per proteomap (default 100). Total molecules = number of proteomaps * num_decode.
- `--batch_size`: Batch size for generation (default 20). Affects processing speed but not total count.
- Example: If proteomap file has 10 molecules and num_decode=50, generates ~500 molecules.

Best model is saved as `model_best.pt` based on target efficiency.

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
