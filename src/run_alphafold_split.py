# Copyright 2021 DeepMind Technologies Limited
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Full AlphaFold protein structure prediction script."""
import json
import os
import pathlib
import pickle
import random
import sys
import time
from typing import Dict

from absl import app
from absl import flags
from absl import logging
import numpy as np

from alphafold.common import protein
from alphafold.data import pipeline
from alphafold.data import parsers
from alphafold.data import templates
from alphafold.model import data
from alphafold.model import config
from alphafold.model import model
from alphafold.relax import relax
# Internal import (7716).

flags.DEFINE_list('fasta_paths', None, 'Paths to FASTA files, each containing '
                  'one sequence. Paths should be separated by commas. '
                  'All FASTA paths must have a unique basename as the '
                  'basename is used to name the output directories for '
                  'each prediction.')
flags.DEFINE_string('output_dir', None, 'Path to a directory that will '
                    'store the results.')
flags.DEFINE_list('model_names', None, 'Names of models to use.')
flags.DEFINE_string('data_dir', None, 'Path to directory of supporting data.')
flags.DEFINE_string('jackhmmer_binary_path', '/usr/bin/jackhmmer',
                    'Path to the JackHMMER executable.')
flags.DEFINE_string('hhblits_binary_path', '/usr/bin/hhblits',
                    'Path to the HHblits executable.')
flags.DEFINE_string('hhsearch_binary_path', '/usr/bin/hhsearch',
                    'Path to the HHsearch executable.')
flags.DEFINE_string('kalign_binary_path', '/usr/bin/kalign',
                    'Path to the Kalign executable.')
flags.DEFINE_string('uniref90_database_path', None, 'Path to the Uniref90 '
                    'database for use by JackHMMER.')
flags.DEFINE_string('mgnify_database_path', None, 'Path to the MGnify '
                    'database for use by JackHMMER.')
flags.DEFINE_string('bfd_database_path', None, 'Path to the BFD '
                    'database for use by HHblits.')
flags.DEFINE_string('uniclust30_database_path', None, 'Path to the Uniclust30 '
                    'database for use by HHblits.')
flags.DEFINE_string('pdb70_database_path', None, 'Path to the PDB70 '
                    'database for use by HHsearch.')
flags.DEFINE_string('template_mmcif_dir', None, 'Path to a directory with '
                    'template mmCIF structures, each named <pdb_id>.cif')
flags.DEFINE_string('max_template_date', None, 'Maximum template release date '
                    'to consider. Important if folding historical test sets.')
flags.DEFINE_string('obsolete_pdbs_path', None, 'Path to file containing a '
                    'mapping from obsolete PDB IDs to the PDB IDs of their '
                    'replacements.')
flags.DEFINE_enum('preset', 'full_dbs', ['full_dbs', 'casp14'],
                  'Choose preset model configuration - no ensembling '
                  '(full_dbs) or 8 model ensemblings (casp14).')
flags.DEFINE_boolean('benchmark', False, 'Run multiple JAX model evaluations '
                     'to obtain a timing that excludes the compilation time, '
                     'which should be more indicative of the time required for '
                     'inferencing many proteins.')
flags.DEFINE_integer('random_seed', None, 'The random seed for the data '
                     'pipeline. By default, this is randomly generated. Note '
                     'that even if this is set, Alphafold may still not be '
                     'deterministic, because processes like GPU inference are '
                     'nondeterministic.')
FLAGS = flags.FLAGS

MAX_TEMPLATE_HITS = 20
RELAX_MAX_ITERATIONS = 0
RELAX_ENERGY_TOLERANCE = 2.39
RELAX_STIFFNESS = 10.0
RELAX_EXCLUDE_RESIDUES = []
RELAX_MAX_OUTER_ITERATIONS = 20



def _process_with_precomputed_msas(
    input_fasta_path,
    msa_output_dir,
    data_pipeline):
  """Build AlphaFold features using MSA files already present on disk."""

  with open(input_fasta_path) as f:
    input_fasta_str = f.read()

  input_seqs, input_descs = parsers.parse_fasta(input_fasta_str)

  if len(input_seqs) != 1:
    raise ValueError(
        f'More than one input sequence found in {input_fasta_path}.')

  input_sequence = input_seqs[0]
  input_description = input_descs[0]
  num_res = len(input_sequence)

  uniref90_path = os.path.join(
      msa_output_dir, 'uniref90_hits.sto')
  mgnify_path = os.path.join(
      msa_output_dir, 'mgnify_hits.sto')
  bfd_path = os.path.join(
      msa_output_dir, 'bfd_uniclust_hits.a3m')

  required = [
      uniref90_path,
      mgnify_path,
      bfd_path,
  ]

  for path in required:
    if not os.path.exists(path):
      raise FileNotFoundError(
          f'Required precomputed MSA file is missing: {path}')

  logging.info(
      'Reusing precomputed MSA files from %s',
      msa_output_dir)

  with open(uniref90_path) as f:
    uniref90_sto = f.read()

  with open(mgnify_path) as f:
    mgnify_sto = f.read()

  with open(bfd_path) as f:
    bfd_a3m = f.read()

  # HHsearch is relatively short and must be regenerated
  # because its output was not saved by AlphaFold 2.0.
  uniref90_msa_as_a3m = parsers.convert_stockholm_to_a3m(
      uniref90_sto,
      max_sequences=data_pipeline.uniref_max_hits)

  logging.info(
      'Running HHsearch using the existing UniRef90 MSA')

  hhsearch_result = (
      data_pipeline.hhsearch_pdb70_runner.query(
          uniref90_msa_as_a3m))

  uniref90_msa, uniref90_deletion_matrix = (
      parsers.parse_stockholm(uniref90_sto))

  mgnify_msa, mgnify_deletion_matrix = (
      parsers.parse_stockholm(mgnify_sto))

  bfd_msa, bfd_deletion_matrix = (
      parsers.parse_a3m(bfd_a3m))

  mgnify_msa = mgnify_msa[
      :data_pipeline.mgnify_max_hits]
  mgnify_deletion_matrix = (
      mgnify_deletion_matrix[
          :data_pipeline.mgnify_max_hits])

  hhsearch_hits = parsers.parse_hhr(
      hhsearch_result)

  templates_result = (
      data_pipeline.template_featurizer.get_templates(
          query_sequence=input_sequence,
          query_pdb_code=None,
          query_release_date=None,
          hhr_hits=hhsearch_hits))

  sequence_features = pipeline.make_sequence_features(
      sequence=input_sequence,
      description=input_description,
      num_res=num_res)

  msa_features = pipeline.make_msa_features(
      msas=(
          uniref90_msa,
          bfd_msa,
          mgnify_msa),
      deletion_matrices=(
          uniref90_deletion_matrix,
          bfd_deletion_matrix,
          mgnify_deletion_matrix))

  return {
      **sequence_features,
      **msa_features,
      **templates_result.features
  }


def _install_template_fallback():
  """Retry missing template CIF files from a local directory."""

  fallback_dir = os.environ.get(
      'AF_MMCIF_FALLBACK_DIR')

  if not fallback_dir:
    return

  if not os.path.isdir(fallback_dir):
    raise ValueError(
        f'Fallback mmCIF directory does not exist: '
        f'{fallback_dir}')

  original = templates._process_single_hit

  def wrapped(*args, **kwargs):
    try:
      return original(*args, **kwargs)

    except FileNotFoundError as original_error:
      logging.warning(
          'Template missing from shared database. '
          'Retrying from fallback directory %s',
          fallback_dir)

      # mmcif_dir is argument 4 in AlphaFold 2.0.
      if 'mmcif_dir' in kwargs:
        retry_kwargs = dict(kwargs)
        retry_kwargs['mmcif_dir'] = fallback_dir

        try:
          return original(
              *args,
              **retry_kwargs)
        except FileNotFoundError:
          raise original_error

      if len(args) >= 4:
        retry_args = list(args)
        retry_args[3] = fallback_dir

        try:
          return original(
              *retry_args,
              **kwargs)
        except FileNotFoundError:
          raise original_error

      raise original_error

  templates._process_single_hit = wrapped


def predict_structure(
    fasta_path: str,
    fasta_name: str,
    output_dir_base: str,
    data_pipeline: pipeline.DataPipeline,
    model_runners: Dict[str, model.RunModel],
    amber_relaxer: relax.AmberRelaxation,
    benchmark: bool,
    random_seed: int):
  """Predicts structure using AlphaFold for the given sequence."""
  timings = {}
  output_dir = os.path.join(output_dir_base, fasta_name)
  if not os.path.exists(output_dir):
    os.makedirs(output_dir)
  msa_output_dir = os.path.join(output_dir, 'msas')
  if not os.path.exists(msa_output_dir):
    os.makedirs(msa_output_dir)

  # Split execution into CPU feature-generation and GPU prediction stages.
  stage = os.environ.get('AF_STAGE', 'all')
  features_output_path = os.path.join(output_dir, 'features.pkl')

  if stage == 'predict':
    logging.info('Loading precomputed features from %s', features_output_path)
    with open(features_output_path, 'rb') as f:
      feature_dict = pickle.load(f)
    timings['features'] = 0.0

  else:
    t_0 = time.time()

    if os.environ.get('AF_REUSE_MSAS', '0') == '1':
      logging.info(
          'AF_REUSE_MSAS=1: using existing MSA files')
      feature_dict = _process_with_precomputed_msas(
          input_fasta_path=fasta_path,
          msa_output_dir=msa_output_dir,
          data_pipeline=data_pipeline)
    else:
      logging.info(
          'Running AlphaFold data pipeline / MSA generation')
      feature_dict = data_pipeline.process(
          input_fasta_path=fasta_path,
          msa_output_dir=msa_output_dir)

    timings['features'] = time.time() - t_0

    logging.info('Writing features to %s', features_output_path)
    with open(features_output_path, 'wb') as f:
      pickle.dump(feature_dict, f, protocol=4)

    if stage == 'features':
      logging.info('Feature-generation stage complete. Stopping before model inference.')
      return

  relaxed_pdbs = {}
  plddts = {}

  # Run the models.
  for model_name, model_runner in model_runners.items():
    logging.info('Running model %s', model_name)
    t_0 = time.time()
    processed_feature_dict = model_runner.process_features(
        feature_dict, random_seed=random_seed)
    timings[f'process_features_{model_name}'] = time.time() - t_0

    t_0 = time.time()
    prediction_result = model_runner.predict(processed_feature_dict)
    t_diff = time.time() - t_0
    timings[f'predict_and_compile_{model_name}'] = t_diff
    logging.info(
        'Total JAX model %s predict time (includes compilation time, see --benchmark): %.0f?',
        model_name, t_diff)

    if benchmark:
      t_0 = time.time()
      model_runner.predict(processed_feature_dict)
      timings[f'predict_benchmark_{model_name}'] = time.time() - t_0

    # Get mean pLDDT confidence metric.
    plddts[model_name] = np.mean(prediction_result['plddt'])

    # Save the model outputs.
    result_output_path = os.path.join(output_dir, f'result_{model_name}.pkl')
    with open(result_output_path, 'wb') as f:
      pickle.dump(prediction_result, f, protocol=4)

    unrelaxed_protein = protein.from_prediction(processed_feature_dict,
                                                prediction_result)

    unrelaxed_pdb_path = os.path.join(output_dir, f'unrelaxed_{model_name}.pdb')
    with open(unrelaxed_pdb_path, 'w') as f:
      f.write(protein.to_pdb(unrelaxed_protein))

    # Relax the prediction.
    t_0 = time.time()
    relaxed_pdb_str, _, _ = amber_relaxer.process(prot=unrelaxed_protein)
    timings[f'relax_{model_name}'] = time.time() - t_0

    relaxed_pdbs[model_name] = relaxed_pdb_str

    # Save the relaxed PDB.
    relaxed_output_path = os.path.join(output_dir, f'relaxed_{model_name}.pdb')
    with open(relaxed_output_path, 'w') as f:
      f.write(relaxed_pdb_str)

  # Rank by pLDDT and write out relaxed PDBs in rank order.
  ranked_order = []
  for idx, (model_name, _) in enumerate(
      sorted(plddts.items(), key=lambda x: x[1], reverse=True)):
    ranked_order.append(model_name)
    ranked_output_path = os.path.join(output_dir, f'ranked_{idx}.pdb')
    with open(ranked_output_path, 'w') as f:
      f.write(relaxed_pdbs[model_name])

  ranking_output_path = os.path.join(output_dir, 'ranking_debug.json')
  with open(ranking_output_path, 'w') as f:
    f.write(json.dumps({'plddts': plddts, 'order': ranked_order}, indent=4))

  logging.info('Final timings for %s: %s', fasta_name, timings)

  timings_output_path = os.path.join(output_dir, 'timings.json')
  with open(timings_output_path, 'w') as f:
    f.write(json.dumps(timings, indent=4))


def main(argv):
  if len(argv) > 1:
    raise app.UsageError('Too many command-line arguments.')

  if FLAGS.preset == 'full_dbs':
    num_ensemble = 1
  elif FLAGS.preset == 'casp14':
    num_ensemble = 8

  # Check for duplicate FASTA file names.
  fasta_names = [pathlib.Path(p).stem for p in FLAGS.fasta_paths]
  if len(fasta_names) != len(set(fasta_names)):
    raise ValueError('All FASTA paths must have a unique basename.')

  _install_template_fallback()

  template_featurizer = templates.TemplateHitFeaturizer(
      mmcif_dir=FLAGS.template_mmcif_dir,
      max_template_date=FLAGS.max_template_date,
      max_hits=MAX_TEMPLATE_HITS,
      kalign_binary_path=FLAGS.kalign_binary_path,
      release_dates_path=None,
      obsolete_pdbs_path=FLAGS.obsolete_pdbs_path)

  data_pipeline = pipeline.DataPipeline(
      jackhmmer_binary_path=FLAGS.jackhmmer_binary_path,
      hhblits_binary_path=FLAGS.hhblits_binary_path,
      hhsearch_binary_path=FLAGS.hhsearch_binary_path,
      uniref90_database_path=FLAGS.uniref90_database_path,
      mgnify_database_path=FLAGS.mgnify_database_path,
      bfd_database_path=FLAGS.bfd_database_path,
      uniclust30_database_path=FLAGS.uniclust30_database_path,
      pdb70_database_path=FLAGS.pdb70_database_path,
      template_featurizer=template_featurizer)

  model_runners = {}
  for model_name in FLAGS.model_names:
    model_config = config.model_config(model_name)
    model_config.data.eval.num_ensemble = num_ensemble
    model_params = data.get_model_haiku_params(
        model_name=model_name, data_dir=FLAGS.data_dir)
    model_runner = model.RunModel(model_config, model_params)
    model_runners[model_name] = model_runner

  logging.info('Have %d models: %s', len(model_runners),
               list(model_runners.keys()))

  amber_relaxer = relax.AmberRelaxation(
      max_iterations=RELAX_MAX_ITERATIONS,
      tolerance=RELAX_ENERGY_TOLERANCE,
      stiffness=RELAX_STIFFNESS,
      exclude_residues=RELAX_EXCLUDE_RESIDUES,
      max_outer_iterations=RELAX_MAX_OUTER_ITERATIONS)

  random_seed = FLAGS.random_seed
  if random_seed is None:
    random_seed = random.randrange(sys.maxsize)
  logging.info('Using random seed %d for the data pipeline', random_seed)

  # Predict structure for each of the sequences.
  for fasta_path, fasta_name in zip(FLAGS.fasta_paths, fasta_names):
    predict_structure(
        fasta_path=fasta_path,
        fasta_name=fasta_name,
        output_dir_base=FLAGS.output_dir,
        data_pipeline=data_pipeline,
        model_runners=model_runners,
        amber_relaxer=amber_relaxer,
        benchmark=FLAGS.benchmark,
        random_seed=random_seed)


if __name__ == '__main__':
  flags.mark_flags_as_required([
      'fasta_paths',
      'output_dir',
      'model_names',
      'data_dir',
      'preset',
      'uniref90_database_path',
      'mgnify_database_path',
      'uniclust30_database_path',
      'bfd_database_path',
      'pdb70_database_path',
      'template_mmcif_dir',
      'max_template_date',
      'obsolete_pdbs_path',
  ])

  app.run(main)
