from abc import ABC, abstractmethod


import attrs



@attrs.define
class Mapping(ABC):
    _xyz = attrs.field()


    @abstractmethod
    def _alpha_mapping(self):
        pass

    @abstractmethod
    def _beta_mapping(self):
        pass

