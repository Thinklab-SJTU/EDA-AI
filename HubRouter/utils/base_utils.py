import os
import importlib
from collections import defaultdict
from typing import Any

import torch
import lightning.pytorch.callbacks as plc
from omegaconf.base import ContainerMetadata, Metadata
from omegaconf.dictconfig import DictConfig
from omegaconf.nodes import AnyNode

# Lightning saves the model config (an OmegaConf object) inside each .ckpt, and
# torch.load(weights_only=True) rejects these types unless they are allowed explicitly.
CHECKPOINT_TYPES = [DictConfig, ContainerMetadata, Metadata, AnyNode, defaultdict, dict, Any]

def instantiate_from_config(config):
    return get_obj_from_str(config["target"])(**config.get("params", dict()))

def get_obj_from_str(string, reload=False):
    module, cls = string.rsplit(".", 1)
    if reload:
        module_imp = importlib.import_module(module)
        importlib.reload(module_imp)
    return getattr(importlib.import_module(module, package=None), cls)

def load_checkpoint(path, map_location=None):
    with torch.serialization.safe_globals(CHECKPOINT_TYPES):
        return torch.load(path, map_location=map_location, weights_only=True)

def examine_dir(dir):
    if os.path.exists(dir):
        pass
    else:
        os.mkdir(dir)
        print(f'make directory: {dir}')

def load_callbacks(monitor='val_loss'):
    callbacks = []
    callbacks.append(plc.EarlyStopping(
        monitor=monitor,
        mode='min',
        patience=20
    ))

    callbacks.append(plc.ModelCheckpoint(
        monitor=monitor,
        filename='best-{epoch:02d}-{val_loss:.6f}',
        save_top_k=1,
        mode='min',
        save_last=True
    ))

    callbacks.append(plc.LearningRateMonitor(
            logging_interval='epoch'))
    return callbacks
    