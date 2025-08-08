from abc import ABC, abstractmethod


import attrs


from . import plot_acc




@attrs.define
class Estimator(ABC):
    """Estimator ABC.

    Parameters
    ----------
        dr_mu_s : 
    """

    # Calculated values
    _dr_mu_s = attrs.field()
    _dr_sigma_pi = attrs.field()
    _dd_mu_s = attrs.field()
    _dd_sigma_pi = attrs.field()
    _rd_mu_s  = attrs.field()
    _rd_sigma_pi = attrs.field()
    _rr_mu_s = attrs.field()
    _rr_sigma_pi = attrs.field()

    @property
    def dr_mu_s(self):
        return self._dr_mu_s
    @property
    def dr_sigma_pi(self):
        return self._dr_sigma_pi
    @property
    def dd_mu_s(self):
        return self._dd_mu_s
    @property
    def dd_sigma_pi(self):
        return self._dd_sigma_pi
    @property
    def rd_mu_s(self):
        return self._rd_mu_s
    @property
    def rd_sigma_pi(self):
        return self._rd_sigma_pi
    @property
    def rr_mu_s(self):
        return self._rr_mu_s
    @property
    def rr_sigma_pi(self):
        return self._rr_sigma_pi



    # Plot accessor
    plot: "plot_acc.VGCFPlotter" = attrs.field(
        init=False,
        default=attrs.Factory(
            lambda self: plot_acc.VGCFEstimatorPlotter(self), takes_self=True
        ),
    )

    @abstractmethod
    def xi_mu_s(self):
        pass

    @abstractmethod
    def xi_sigma_pi(self):
        pass

    @abstractmethod
    def xi_mu_s_multiples(self):
        pass

