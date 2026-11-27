import shutil
from cpymad.madx import Madx
import xtrack as xt
from pathlib import Path

# Using cpymad as native mad loaded of xtrack does not support crabcavity
mad = Madx()
mad.call('/Users/lisepauwels/phd/code/sps-xsuite-model/external/acc-models-sps/sps.seq')
mad.beam()
mad.use('SPS')

line = xt.Line.from_madx_sequence(
    mad.sequence.SPS,
    deferred_expressions=True,
)

line.to_json('sps.json')