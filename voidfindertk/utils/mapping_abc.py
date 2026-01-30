from abc import ABC, abstractmethod


import attrs

import numpy as np


@attrs.define
class Mapping(ABC):
    _xyz = attrs.field()
    _rv = attrs.field()


    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass

