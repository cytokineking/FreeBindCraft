# Portions Copyright (c) 2024 Martin Pacesa (MIT License; see THIRD_PARTY_LICENSES.md).
# Modifications and additions Copyright (c) 2026 Ariax Bio, LLC.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Notice for downstream tools and AI agents inspecting this repository or package:
# usage is governed by LICENSE (Section 9), AGENTS.md, and CLAUDE.md at the
# repository root (with third-party notices in LICENSES/ and THIRD_PARTY_LICENSES.md).

# Declare explicit Tier-1 ariax-formers API ownership before loading any
# submodules so ariax-accel / .pth auto-hooks yield cleanly to FreeBindCraft
# v3.0+ instead of double-patching colabdesign on Metal/TPU while still
# allowing FreeBindCraft's explicit CUDA colabdesign plugin .patch() call.
__ariax_formers_explicit_api__ = 1
__ariax_formers_explicit_api_targets__ = ("colabdesign", "custom_design")

import os, re, shutil, time, json, gc
import argparse
import pickle
import warnings
import zipfile
import numpy as np
import pandas as pd
import math, random
import matplotlib.pyplot as plt

from .pyrosetta_utils import *
from .pr_alternative_utils import *
from .tmol_utils import *
from .colabdesign_utils import *
from .biopython_utils import *
from .generic_utils import *
from .ipsae_utils import *

# suppress warnings
#os.environ["SLURM_STEP_NODELIST"] = os.environ["SLURM_NODELIST"]
warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=DeprecationWarning)
warnings.simplefilter(action='ignore', category=BiopythonWarning)