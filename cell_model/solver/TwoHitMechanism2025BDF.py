import math

#
# Components and variables
#

class CL_type_ca_current_d_gate:
    def __init__(self):
        self.d = None
        self.d_d = None
        self.d_inf = None
        self.alpha_d = None
        self.beta_d = None
        self.gamma_d = None
        self.tau_d = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.d = 3.373e-05
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_d = 1.4 / (1.0 + math.exp((-35.0 - c_membrane.V) / 13.0)) + 0.25
        self.beta_d = 1.4 / (1.0 + math.exp((c_membrane.V + 5.0) / 5.0))
        self.d_inf = 1.0 / (1.0 + math.exp((-8.0 - c_membrane.V) / 7.5))
        self.gamma_d = 1.0 / (1.0 + math.exp((50.0 - c_membrane.V) / 20.0))
        self.tau_d = 1.0 * self.alpha_d * self.beta_d + self.gamma_d
        self.d_d = (self.d_inf - self.d) / self.tau_d

class CL_type_ca_current_f2_gate:
    def __init__(self):
        self.f2 = None
        self.d_f2 = None
        self.f2_inf = None
        self.tau_f2 = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.f2 = 0.9755
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.f2_inf = 0.67 / (1.0 + math.exp((c_membrane.V + 35.0) / 7.0)) + 0.33
        self.tau_f2 = 562.0 * math.exp(-(c_membrane.V + 27.0)**2.0 / 240.0) + 31.0 / (1.0 + math.exp((25.0 - c_membrane.V) / 10.0)) + 80.0 / (1.0 + math.exp((c_membrane.V + 30.0) / 10.0))
        self.d_f2 = (self.f2_inf - self.f2) / self.tau_f2

class CL_type_ca_current_fcass_gate:
    def __init__(self):
        self.fCass = None
        self.d_fcass = None
        self.fCass_inf = None
        self.tau_fCass = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.fCass = 0.9953
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.fCass_inf = 0.6 / (1.0 + (c_calcium_dynamics.Ca_ss / 0.05)**2.0) + 0.4
        self.tau_fCass = 80.0 / (1.0 + (c_calcium_dynamics.Ca_ss / 0.05)**2.0) + 2.0
        self.d_fcass = (self.fCass_inf - self.fCass) / self.tau_fCass

class CL_type_ca_current_f_gate:
    def __init__(self):
        self.f = None
        self.d_f = None
        self.f_inf = None
        self.tau_f = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.f = 0.7888
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.f_inf = 1.0 / (1.0 + math.exp((c_membrane.V + 20.0) / 7.0))
        self.tau_f = 1102.5 * math.exp(-(c_membrane.V + 27.0)**2.0 / 225.0) + 200.0 / (1.0 + math.exp((13.0 - c_membrane.V) / 10.0)) + 180.0 / (1.0 + math.exp((c_membrane.V + 30.0) / 10.0)) + 20.0
        self.d_f = (self.f_inf - self.f) / self.tau_f

class CCalcium_pump_current:
    def __init__(self):
        self.i_p_Ca = None
        self.g_pCa = None
        self.K_pCa = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.K_pCa = 0.0005
        self.g_pCa = 0.1238
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.i_p_Ca = self.g_pCa * c_calcium_dynamics.Ca_i / (c_calcium_dynamics.Ca_i + self.K_pCa)

class CEnvironment:
    def __init__(self):
        self.time = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        c_environment.time = engine.time

class CFast_sodium_current_h_gate:
    def __init__(self):
        self.h = None
        self.d_h = None
        self.h_inf = None
        self.alpha_h = None
        self.beta_h = None
        self.tau_h = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.h = 0.7444
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_h = (0.057 * math.exp(-(c_membrane.V + 80.0) / 6.8) if (c_membrane.V < -40.0) else 0.0)
        self.beta_h = (2.7 * math.exp(0.079 * c_membrane.V) + 310000.0 * math.exp(0.3485 * c_membrane.V) if (c_membrane.V < -40.0) else 0.77 / (0.13 * (1.0 + math.exp((c_membrane.V + 10.66) / -11.1))))
        self.h_inf = 1.0 / (1.0 + math.exp((c_membrane.V + 71.55) / 7.43))**2.0
        self.tau_h = 1.0 / (self.alpha_h + self.beta_h)
        self.d_h = (self.h_inf - self.h) / self.tau_h

class CFast_sodium_current_j_gate:
    def __init__(self):
        self.j = None
        self.d_j = None
        self.j_inf = None
        self.alpha_j = None
        self.beta_j = None
        self.tau_j = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.j = 0.7045
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_j = ((-25428.0 * math.exp(0.2444 * c_membrane.V) - 6.948e-06 * math.exp(-0.04391 * c_membrane.V)) * (c_membrane.V + 37.78) / 1.0 / (1.0 + math.exp(0.311 * (c_membrane.V + 79.23))) if (c_membrane.V < -40.0) else 0.0)
        self.beta_j = (0.02424 * math.exp(-0.01052 * c_membrane.V) / (1.0 + math.exp(-0.1378 * (c_membrane.V + 40.14))) if (c_membrane.V < -40.0) else 0.6 * math.exp(0.057 * c_membrane.V) / (1.0 + math.exp(-0.1 * (c_membrane.V + 32.0))))
        self.j_inf = 1.0 / (1.0 + math.exp((c_membrane.V + 71.55) / 7.43))**2.0
        self.tau_j = 1.0 / (self.alpha_j + self.beta_j)
        self.d_j = (self.j_inf - self.j) / self.tau_j

class CFast_sodium_current_m_gate:
    def __init__(self):
        self.m = None
        self.d_m = None
        self.m_inf = None
        self.alpha_m = None
        self.beta_m = None
        self.tau_m = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.m = 0.00172
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_m = 1.0 / (1.0 + math.exp((-60.0 - c_membrane.V) / 5.0))
        self.beta_m = 0.1 / (1.0 + math.exp((c_membrane.V + 35.0) / 5.0)) + 0.1 / (1.0 + math.exp((c_membrane.V - 50.0) / 200.0))
        self.m_inf = 1.0 / (1.0 + math.exp((-56.86 - c_membrane.V) / 9.03))**2.0
        self.tau_m = 1.0 * self.alpha_m * self.beta_m
        self.d_m = (self.m_inf - self.m) / self.tau_m

class CRapid_time_dependent_potassium_current_xr1_gate:
    def __init__(self):
        self.Xr1 = None
        self.d_xr1 = None
        self.xr1_inf = None
        self.alpha_xr1 = None
        self.beta_xr1 = None
        self.tau_xr1 = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.Xr1 = 0.00621
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_xr1 = 450.0 / (1.0 + math.exp((-45.0 - c_membrane.V) / 10.0))
        self.beta_xr1 = 6.0 / (1.0 + math.exp((c_membrane.V + 30.0) / 11.5))
        self.xr1_inf = 1.0 / (1.0 + math.exp((-26.0 - c_membrane.V) / 7.0))
        self.tau_xr1 = 1.0 * self.alpha_xr1 * self.beta_xr1
        self.d_xr1 = (self.xr1_inf - self.Xr1) / self.tau_xr1

class CRapid_time_dependent_potassium_current_xr2_gate:
    def __init__(self):
        self.Xr2 = None
        self.d_xr2 = None
        self.xr2_inf = None
        self.alpha_xr2 = None
        self.beta_xr2 = None
        self.tau_xr2 = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.Xr2 = 0.4712
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_xr2 = 3.0 / (1.0 + math.exp((-60.0 - c_membrane.V) / 20.0))
        self.beta_xr2 = 1.12 / (1.0 + math.exp((c_membrane.V - 60.0) / 20.0))
        self.xr2_inf = 1.0 / (1.0 + math.exp((c_membrane.V + 88.0) / 24.0))
        self.tau_xr2 = 1.0 * self.alpha_xr2 * self.beta_xr2
        self.d_xr2 = (self.xr2_inf - self.Xr2) / self.tau_xr2

class CSlow_time_dependent_potassium_current_xs_gate:
    def __init__(self):
        self.Xs = None
        self.d_xs = None
        self.xs_inf = None
        self.alpha_xs = None
        self.beta_xs = None
        self.tau_xs = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.Xs = 0.0095
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.alpha_xs = 1400.0 / math.sqrt(1.0 + math.exp((5.0 - c_membrane.V) / 6.0))
        self.beta_xs = 1.0 / (1.0 + math.exp((c_membrane.V - 35.0) / 15.0))
        self.xs_inf = 1.0 / (1.0 + math.exp((-5.0 - c_membrane.V) / 14.0))
        self.tau_xs = 1.0 * self.alpha_xs * self.beta_xs + 80.0
        self.d_xs = (self.xs_inf - self.Xs) / self.tau_xs

class CTransient_outward_current_r_gate:
    def __init__(self):
        self.r = None
        self.d_r = None
        self.r_inf = None
        self.tau_r = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.r = 2.42e-08
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.r_inf = 1.0 / (1.0 + math.exp((20.0 - c_membrane.V) / 6.0))
        self.tau_r = 9.5 * math.exp(-(c_membrane.V + 40.0)**2.0 / 1800.0) + 0.8
        self.d_r = (self.r_inf - self.r) / self.tau_r

class CTransient_outward_current_s_gate:
    def __init__(self):
        self.s = None
        self.d_s = None
        self.s_inf = None
        self.tau_s = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.s = 0.999998
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.s_inf = 1.0 / (1.0 + math.exp((c_membrane.V + 20.0) / 5.0))
        self.tau_s = 85.0 * math.exp(-(c_membrane.V + 45.0)**2.0 / 320.0) + 5.0 / (1.0 + math.exp((c_membrane.V - 20.0) / 5.0)) + 3.0
        self.d_s = (self.s_inf - self.s) / self.tau_s

class CStretch_drive:
    def __init__(self):
        self.lambda_S  = 1.0
        self.lam_base  = 0.019
        self.lam_amp   = 0.006
        self.lam_BCL   = 1000.0
        self.lam_phase = 0.0
        self.record = None

    def update(self):
        t = engine.time
        phi = 2.0 * math.pi * ((t % self.lam_BCL) / self.lam_BCL) + self.lam_phase
        self.lambda_S = 1.0 + self.lam_base + self.lam_amp * math.sin(phi)
        if self.record:
            self.record(engine.time, self.lambda_S)


class CPiezo_current:
    def __init__(self):
        self.i_Piezo_Na = 0.0
        self.i_Piezo_K  = 0.0
        self.i_Piezo_Ca = 0.0
        self.i_Piezo    = 1.0

        self.g_Piezo_Na = 0.0007239819004524887
        self.g_Piezo_K  = 0.0006733031674208145
        self.g_Piezo_Ca = 0.00020271493212669687

        self.lambda_half = 0.042
        self.k_lambda    = 0.010
        self.scale_chronic = 1.0
        self.enable_piezo  = 1.0
        self.Na_piezo_recorder = None
        self.K_piezo_recorder = None
        self.Ca_piezo_recorder = None
        self.i_Piezo_recorder = None

    def update(self):
        eps = c_stretch_drive.lambda_S - 1.0
        A = 1.0 / (1.0 + math.exp(-(eps - self.lambda_half) / self.k_lambda))
        self.i_Piezo_Na = self.enable_piezo * self.g_Piezo_Na * self.scale_chronic * A * (c_membrane.V - c_reversal_potentials.E_Na)
        self.i_Piezo_K  = self.enable_piezo * self.g_Piezo_K  * self.scale_chronic * A * (c_membrane.V - c_reversal_potentials.E_K)
        self.i_Piezo_Ca = self.enable_piezo * self.g_Piezo_Ca * self.scale_chronic * A * (c_membrane.V - c_reversal_potentials.E_Ca)

        self.i_Piezo = self.i_Piezo_Na + self.i_Piezo_K + self.i_Piezo_Ca
        if self.Na_piezo_recorder:
            self.Na_piezo_recorder(engine.time, self.i_Piezo_Na)
        if self.K_piezo_recorder:
            self.K_piezo_recorder(engine.time, self.i_Piezo_K)
        if self.Ca_piezo_recorder:
            self.Ca_piezo_recorder(engine.time, self.i_Piezo_Ca)
        if self.i_Piezo_recorder:
            self.i_Piezo_recorder(engine.time, self.i_Piezo)


class CMembrane:
    def __init__(self):
        self.V = None
        self.d_v = None
        self.R = None
        self.T = None
        self.F = None
        self.Cm = None
        self.V_c = None
        self.i_Stim = None
        self.stim_start = None
        self.stim_period = None
        self.stim_duration = None
        self.stim_amplitude = None
        self.S1pulses = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.Cm = 0.185
        self.F = 9.64853414999999950e+04
        self.R = 8314.472
        self.S1pulses = 3000.0
        self.T = 310.0
        self.V_c = 0.016404
        self.stim_amplitude = 52.0
        self.stim_duration = 1.0
        self.stim_period = 1000.0
        self.stim_start = 0.0
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.V = -85.23
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.i_Stim = (-self.stim_amplitude if (((c_environment.time - math.floor(c_environment.time / self.stim_period) * self.stim_period >= self.stim_start) and (c_environment.time - math.floor(c_environment.time / self.stim_period) * self.stim_period <= self.stim_start + self.stim_duration)) and (c_environment.time <= self.S1pulses * self.stim_period + self.stim_start + self.stim_duration)) else 0.0)

class CReversal_potentials:
    def __init__(self):
        self.E_Na = None
        self.E_K = None
        self.E_Ks = None
        self.E_Ca = None
        self.P_kna = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.P_kna = 0.03
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.E_Na = 0.0
        self.E_K  = 0.0
        self.E_Ks = 0.0
        self.E_Ca = 0.0
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CInward_rectifier_potassium_current:
    def __init__(self):
        self.i_K1 = None
        self.g_K1 = None
        self.xK1_inf = None
        self.alpha_K1 = None
        self.beta_K1 = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_K1 = 5.405
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CRapid_time_dependent_potassium_current:
    def __init__(self):
        self.i_Kr = None
        self.g_Kr = None
        self.recorder = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_Kr = 0.2295
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CSlow_time_dependent_potassium_current:
    def __init__(self):
        self.i_Ks = None
        self.g_Ks = None
        self.alpha_IKs = None
        self.recorder = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.alpha_IKs = 1.0
        self.g_Ks = 0.392
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CFast_sodium_current:
    def __init__(self):
        self.i_Na = None
        self.g_Na = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_Na = 14.838
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CSodium_background_current:
    def __init__(self):
        self.i_b_Na = None
        self.g_bna = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_bna = 0.00029
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CL_type_ca_current:
    def __init__(self):
        self.i_CaL = None
        self.g_CaL = None
        self.recorder = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_CaL = 5.174e-05
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CCalcium_background_current:
    def __init__(self):
        self.i_b_Ca = None
        self.g_bca = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_bca = 0.000592
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CTransient_outward_current:
    def __init__(self):
        self.i_to = None
        self.g_to = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_to = 0.294
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CSodium_potassium_pump_current:
    def __init__(self):
        self.i_NaK = None
        self.P_NaK = None
        self.K_mk = None
        self.K_mNa = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.K_mNa = 40.0
        self.K_mk = 1.0
        self.P_NaK = 2.3154
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CSodium_calcium_exchanger_current:
    def __init__(self):
        self.i_NaCa = None
        self.K_NaCa = None
        self.K_sat = None
        self.alpha = None
        self.gamma = None
        self.Km_Ca = None
        self.Km_Nai = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.K_NaCa = 850.0
        self.K_sat = 0.1
        self.Km_Ca = 1.38
        self.Km_Nai = 87.5
        self.alpha = 2.5
        self.gamma = 0.35
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CPotassium_pump_current:
    def __init__(self):
        self.i_p_K = None
        self.g_pK = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.g_pK = 0.0146
    def init(self):
        """
        Resets the state variables to their initial values
        """
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CCalcium_dynamics:
    def __init__(self):
        self.Ca_i = None
        self.d_ca_i = None
        self.Ca_o = None
        self.Ca_SR = None
        self.d_ca_sr = None
        self.Ca_ss = None
        self.d_ca_ss = None
        self.i_rel = None
        self.i_up = None
        self.i_leak = None
        self.i_xfer = None
        self.O = None
        self.R_prime = None
        self.d_r_prime = None
        self.k1 = None
        self.k2 = None
        self.k1_prime = None
        self.k2_prime = None
        self.k3 = None
        self.k4 = None
        self.EC = None
        self.max_sr = None
        self.min_sr = None
        self.kcasr = None
        self.V_rel = None
        self.V_xfer = None
        self.K_up = None
        self.V_leak = None
        self.Vmax_up = None
        self.Ca_i_bufc = None
        self.Ca_sr_bufsr = None
        self.Ca_ss_bufss = None
        self.Buf_c = None
        self.K_buf_c = None
        self.Buf_sr = None
        self.K_buf_sr = None
        self.Buf_ss = None
        self.K_buf_ss = None
        self.V_sr = None
        self.V_ss = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.Buf_c = 0.2
        self.Buf_sr = 10.0
        self.Buf_ss = 0.4
        self.Ca_o = 2.0
        self.EC = 1.5
        self.K_buf_c = 0.001
        self.K_buf_sr = 0.3
        self.K_buf_ss = 0.00025
        self.K_up = 0.00025
        self.V_leak = 0.00036
        self.V_rel = 0.0612
        self.V_sr = 0.001094
        self.V_ss = 5.468e-05
        self.V_xfer = 0.0038
        self.Vmax_up = 5.41874999999999996e-03
        self.k1_prime = 0.15
        self.k2_prime = 0.045
        self.k3 = 0.06
        self.k4 = 0.005
        self.max_sr = 2.5
        self.min_sr = 1.0
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.Ca_i = 0.000126
        self.Ca_SR = 3.64
        self.Ca_ss = 0.00036
        self.R_prime = 0.9073
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        self.Ca_i_bufc = 1.0 / (1.0 + self.Buf_c * self.K_buf_c / (self.Ca_i + self.K_buf_c)**2.0)
        self.Ca_sr_bufsr = 1.0 / (1.0 + self.Buf_sr * self.K_buf_sr / (self.Ca_SR + self.K_buf_sr)**2.0)
        self.Ca_ss_bufss = 1.0 / (1.0 + self.Buf_ss * self.K_buf_ss / (self.Ca_ss + self.K_buf_ss)**2.0)
        self.i_leak = self.V_leak * (self.Ca_SR - self.Ca_i)
        self.i_up = self.Vmax_up / (1.0 + self.K_up**2.0 / self.Ca_i**2.0)
        self.i_xfer = self.V_xfer * (self.Ca_ss - self.Ca_i)
        self.kcasr = self.max_sr - (self.max_sr - self.min_sr) / (1.0 + (self.EC / self.Ca_SR)**2.0)
        self.k1 = self.k1_prime / self.kcasr
        self.k2 = self.k2_prime * self.kcasr
        self.O = self.k1 * self.Ca_ss**2.0 * self.R_prime / (self.k3 + self.k1 * self.Ca_ss**2.0)
        self.d_r_prime = -self.k2 * self.Ca_ss * self.R_prime + self.k4 * (1.0 - self.R_prime)
        self.i_rel = self.V_rel * self.O * (self.Ca_SR - self.Ca_ss)
        self.d_ca_sr = self.Ca_sr_bufsr * (self.i_up - (self.i_rel + self.i_leak))

class CSodium_dynamics:
    def __init__(self):
        self.Na_i = None
        self.d_na_i = None
        self.Na_o = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.Na_o = 140.0
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.Na_i = 8.604
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

class CPotassium_dynamics:
    def __init__(self):
        self.K_i = None
        self.d_k_i = None
        self.K_o = None

        self._constants()
        self.init()
    def _constants(self):
        """
        Sets the constant values
        """
        self.K_o = 5.4
    def init(self):
        """
        Resets the state variables to their initial values
        """
        self.K_i = 136.89
    def update(self):
        """
        Re-calculates all values for the current time and state
        """
        pass

#
# Engine component
#
class Engine:
    """
    Calculates the derivatives in the current state
    """
    def __init__(self):
        self.pace = 0.0
        self.time = 0.0
    def update(self):
        c_l_type_ca_current_d_gate.update()
        c_l_type_ca_current_f2_gate.update()
        c_l_type_ca_current_fcass_gate.update()
        c_l_type_ca_current_f_gate.update()
        c_calcium_pump_current.update()
        c_environment.update()
        c_fast_sodium_current_h_gate.update()
        c_fast_sodium_current_j_gate.update()
        c_fast_sodium_current_m_gate.update()
        c_rapid_time_dependent_potassium_current_xr1_gate.update()
        c_rapid_time_dependent_potassium_current_xr2_gate.update()
        c_slow_time_dependent_potassium_current_xs_gate.update()
        c_transient_outward_current_r_gate.update()
        c_transient_outward_current_s_gate.update()
        c_stretch_drive.update()
        c_reversal_potentials.update()
        c_piezo_current.update()
        c_membrane.update()
        c_inward_rectifier_potassium_current.update()
        c_rapid_time_dependent_potassium_current.update()
        c_slow_time_dependent_potassium_current.update()
        c_fast_sodium_current.update()
        c_sodium_background_current.update()
        c_l_type_ca_current.update()
        c_calcium_background_current.update()
        c_transient_outward_current.update()
        c_sodium_potassium_pump_current.update()
        c_sodium_calcium_exchanger_current.update()
        c_potassium_pump_current.update()
        c_calcium_dynamics.update()
        c_sodium_dynamics.update()
        c_potassium_dynamics.update()
        # Remaining equations
        c_reversal_potentials.E_Ca = 0.5 * c_membrane.R * c_membrane.T / c_membrane.F * math.log(c_calcium_dynamics.Ca_o / c_calcium_dynamics.Ca_i)
        c_reversal_potentials.E_K = c_membrane.R * c_membrane.T / c_membrane.F * math.log(c_potassium_dynamics.K_o / c_potassium_dynamics.K_i)
        c_reversal_potentials.E_Ks = c_membrane.R * c_membrane.T / c_membrane.F * math.log((c_potassium_dynamics.K_o + c_reversal_potentials.P_kna * c_sodium_dynamics.Na_o) / (c_potassium_dynamics.K_i + c_reversal_potentials.P_kna * c_sodium_dynamics.Na_i))
        c_reversal_potentials.E_Na = c_membrane.R * c_membrane.T / c_membrane.F * math.log(c_sodium_dynamics.Na_o / c_sodium_dynamics.Na_i)
        c_l_type_ca_current.i_CaL = c_l_type_ca_current.g_CaL * c_l_type_ca_current_d_gate.d * c_l_type_ca_current_f_gate.f * c_l_type_ca_current_f2_gate.f2 * c_l_type_ca_current_fcass_gate.fCass * 4.0 * (c_membrane.V - 15.0) * c_membrane.F**2.0 / (c_membrane.R * c_membrane.T) * (0.25 * c_calcium_dynamics.Ca_ss * math.exp(2.0 * (c_membrane.V - 15.0) * c_membrane.F / (c_membrane.R * c_membrane.T)) - c_calcium_dynamics.Ca_o) / (math.exp(2.0 * (c_membrane.V - 15.0) * c_membrane.F / (c_membrane.R * c_membrane.T)) - 1.0)
        c_sodium_potassium_pump_current.i_NaK = c_sodium_potassium_pump_current.P_NaK * c_potassium_dynamics.K_o / (c_potassium_dynamics.K_o + c_sodium_potassium_pump_current.K_mk) * c_sodium_dynamics.Na_i / (c_sodium_dynamics.Na_i + c_sodium_potassium_pump_current.K_mNa) / (1.0 + 0.1245 * math.exp(-0.1 * c_membrane.V * c_membrane.F / (c_membrane.R * c_membrane.T)) + 0.0353 * math.exp(-c_membrane.V * c_membrane.F / (c_membrane.R * c_membrane.T)))
        c_sodium_calcium_exchanger_current.i_NaCa = c_sodium_calcium_exchanger_current.K_NaCa * (math.exp(c_sodium_calcium_exchanger_current.gamma * c_membrane.V * c_membrane.F / (c_membrane.R * c_membrane.T)) * c_sodium_dynamics.Na_i**3.0 * c_calcium_dynamics.Ca_o - math.exp((c_sodium_calcium_exchanger_current.gamma - 1.0) * c_membrane.V * c_membrane.F / (c_membrane.R * c_membrane.T)) * c_sodium_dynamics.Na_o**3.0 * c_calcium_dynamics.Ca_i * c_sodium_calcium_exchanger_current.alpha) / ((c_sodium_calcium_exchanger_current.Km_Nai**3.0 + c_sodium_dynamics.Na_o**3.0) * (c_sodium_calcium_exchanger_current.Km_Ca + c_calcium_dynamics.Ca_o) * (1.0 + c_sodium_calcium_exchanger_current.K_sat * math.exp((c_sodium_calcium_exchanger_current.gamma - 1.0) * c_membrane.V * c_membrane.F / (c_membrane.R * c_membrane.T))))
        c_inward_rectifier_potassium_current.alpha_K1 = 0.1 / (1.0 + math.exp(0.06 * (c_membrane.V - c_reversal_potentials.E_K - 200.0)))
        c_inward_rectifier_potassium_current.beta_K1 = (3.0 * math.exp(0.0002 * (c_membrane.V - c_reversal_potentials.E_K + 100.0)) + math.exp(0.1 * (c_membrane.V - c_reversal_potentials.E_K - 10.0))) / (1.0 + math.exp(-0.5 * (c_membrane.V - c_reversal_potentials.E_K)))
        c_rapid_time_dependent_potassium_current.i_Kr = c_rapid_time_dependent_potassium_current.g_Kr * math.sqrt(c_potassium_dynamics.K_o / 5.4) * c_rapid_time_dependent_potassium_current_xr1_gate.Xr1 * c_rapid_time_dependent_potassium_current_xr2_gate.Xr2 * (c_membrane.V - c_reversal_potentials.E_K)
        c_slow_time_dependent_potassium_current.i_Ks = c_slow_time_dependent_potassium_current.alpha_IKs * c_slow_time_dependent_potassium_current.g_Ks * c_slow_time_dependent_potassium_current_xs_gate.Xs**2.0 * (c_membrane.V - c_reversal_potentials.E_Ks)
        c_fast_sodium_current.i_Na = c_fast_sodium_current.g_Na * c_fast_sodium_current_m_gate.m**3.0 * c_fast_sodium_current_h_gate.h * c_fast_sodium_current_j_gate.j * (c_membrane.V - c_reversal_potentials.E_Na)
        c_sodium_background_current.i_b_Na = c_sodium_background_current.g_bna * (c_membrane.V - c_reversal_potentials.E_Na)
        c_calcium_background_current.i_b_Ca = c_calcium_background_current.g_bca * (c_membrane.V - c_reversal_potentials.E_Ca)
        c_transient_outward_current.i_to = c_transient_outward_current.g_to * c_transient_outward_current_r_gate.r * c_transient_outward_current_s_gate.s * (c_membrane.V - c_reversal_potentials.E_K)
        c_potassium_pump_current.i_p_K = c_potassium_pump_current.g_pK * (c_membrane.V - c_reversal_potentials.E_K) / (1.0 + math.exp((25.0 - c_membrane.V) / 5.98))
        c_calcium_dynamics.d_ca_ss = c_calcium_dynamics.Ca_ss_bufss * (-1.0 * c_l_type_ca_current.i_CaL * c_membrane.Cm / (2.0 * 1.0 * c_calcium_dynamics.V_ss * c_membrane.F) + c_calcium_dynamics.i_rel * c_calcium_dynamics.V_sr / c_calcium_dynamics.V_ss - c_calcium_dynamics.i_xfer * c_membrane.V_c / c_calcium_dynamics.V_ss)
        c_inward_rectifier_potassium_current.xK1_inf = c_inward_rectifier_potassium_current.alpha_K1 / (c_inward_rectifier_potassium_current.alpha_K1 + c_inward_rectifier_potassium_current.beta_K1)
        c_calcium_dynamics.d_ca_i = c_calcium_dynamics.Ca_i_bufc * ((c_calcium_dynamics.i_leak - c_calcium_dynamics.i_up) * c_calcium_dynamics.V_sr / c_membrane.V_c + c_calcium_dynamics.i_xfer - 1.0 * (c_calcium_background_current.i_b_Ca + c_calcium_pump_current.i_p_Ca - 2.0 * c_sodium_calcium_exchanger_current.i_NaCa + c_piezo_current.i_Piezo_Ca) * c_membrane.Cm / (2.0 * 1.0 * c_membrane.V_c * c_membrane.F))
        c_sodium_dynamics.d_na_i = -1.0 * (c_fast_sodium_current.i_Na + c_sodium_background_current.i_b_Na + 3.0 * c_sodium_potassium_pump_current.i_NaK + 3.0 * c_sodium_calcium_exchanger_current.i_NaCa + c_piezo_current.i_Piezo_Na) / (1.0 * c_membrane.V_c * c_membrane.F) * c_membrane.Cm
        c_inward_rectifier_potassium_current.i_K1 = c_inward_rectifier_potassium_current.g_K1 * c_inward_rectifier_potassium_current.xK1_inf * math.sqrt(c_potassium_dynamics.K_o / 5.4) * (c_membrane.V - c_reversal_potentials.E_K)
        c_membrane.d_v = -1.0 / 1.0 * (c_inward_rectifier_potassium_current.i_K1 + c_transient_outward_current.i_to + c_rapid_time_dependent_potassium_current.i_Kr + c_slow_time_dependent_potassium_current.i_Ks + c_l_type_ca_current.i_CaL + c_sodium_potassium_pump_current.i_NaK + c_fast_sodium_current.i_Na + c_sodium_background_current.i_b_Na + c_sodium_calcium_exchanger_current.i_NaCa + c_calcium_background_current.i_b_Ca + c_potassium_pump_current.i_p_K + c_calcium_pump_current.i_p_Ca + c_membrane.i_Stim + c_piezo_current.i_Piezo)
        c_potassium_dynamics.d_k_i = -1.0 * (c_inward_rectifier_potassium_current.i_K1 + c_transient_outward_current.i_to + c_rapid_time_dependent_potassium_current.i_Kr + c_slow_time_dependent_potassium_current.i_Ks + c_potassium_pump_current.i_p_K + c_membrane.i_Stim - 2.0 * c_sodium_potassium_pump_current.i_NaK + c_piezo_current.i_Piezo_K) / (1.0 * c_membrane.V_c * c_membrane.F) * c_membrane.Cm
        if c_slow_time_dependent_potassium_current.recorder is not None:
            c_slow_time_dependent_potassium_current.recorder(engine.time, c_slow_time_dependent_potassium_current.i_Ks)
        if c_rapid_time_dependent_potassium_current.recorder is not None:
            c_rapid_time_dependent_potassium_current.recorder(engine.time, c_rapid_time_dependent_potassium_current.i_Kr)
        if c_l_type_ca_current.recorder is not None:
            c_l_type_ca_current.recorder(engine.time, c_l_type_ca_current.i_CaL)
        if c_piezo_current.i_Piezo_recorder is not None:
            c_piezo_current.i_Piezo_recorder(engine.time, c_piezo_current.i_Piezo)

# Create objects, set initial values
#
def init():
    """ (Re-)Initializes the model """
    global c_l_type_ca_current_d_gate
    global c_l_type_ca_current_f2_gate
    global c_l_type_ca_current_fcass_gate
    global c_l_type_ca_current_f_gate
    global c_calcium_pump_current
    global c_environment
    global c_fast_sodium_current_h_gate
    global c_fast_sodium_current_j_gate
    global c_fast_sodium_current_m_gate
    global c_rapid_time_dependent_potassium_current_xr1_gate
    global c_rapid_time_dependent_potassium_current_xr2_gate
    global c_slow_time_dependent_potassium_current_xs_gate
    global c_transient_outward_current_r_gate
    global c_transient_outward_current_s_gate
    global c_stretch_drive
    global c_piezo_current
    global c_membrane
    global c_reversal_potentials
    global c_inward_rectifier_potassium_current
    global c_rapid_time_dependent_potassium_current
    global c_slow_time_dependent_potassium_current
    global c_fast_sodium_current
    global c_sodium_background_current
    global c_l_type_ca_current
    global c_calcium_background_current
    global c_transient_outward_current
    global c_sodium_potassium_pump_current
    global c_sodium_calcium_exchanger_current
    global c_potassium_pump_current
    global c_calcium_dynamics
    global c_sodium_dynamics
    global c_potassium_dynamics
    global engine
    c_l_type_ca_current_d_gate                        = CL_type_ca_current_d_gate()
    c_l_type_ca_current_f2_gate                       = CL_type_ca_current_f2_gate()
    c_l_type_ca_current_fcass_gate                    = CL_type_ca_current_fcass_gate()
    c_l_type_ca_current_f_gate                        = CL_type_ca_current_f_gate()
    c_calcium_pump_current                            = CCalcium_pump_current()
    c_environment                                     = CEnvironment()
    c_fast_sodium_current_h_gate                      = CFast_sodium_current_h_gate()
    c_fast_sodium_current_j_gate                      = CFast_sodium_current_j_gate()
    c_fast_sodium_current_m_gate                      = CFast_sodium_current_m_gate()
    c_rapid_time_dependent_potassium_current_xr1_gate = CRapid_time_dependent_potassium_current_xr1_gate()
    c_rapid_time_dependent_potassium_current_xr2_gate = CRapid_time_dependent_potassium_current_xr2_gate()
    c_slow_time_dependent_potassium_current_xs_gate   = CSlow_time_dependent_potassium_current_xs_gate()
    c_transient_outward_current_r_gate                = CTransient_outward_current_r_gate()
    c_transient_outward_current_s_gate                = CTransient_outward_current_s_gate()
    c_stretch_drive                                   = CStretch_drive()
    c_piezo_current                                   = CPiezo_current()
    c_membrane                                        = CMembrane()
    c_reversal_potentials                             = CReversal_potentials()
    c_inward_rectifier_potassium_current              = CInward_rectifier_potassium_current()
    c_rapid_time_dependent_potassium_current          = CRapid_time_dependent_potassium_current()
    c_slow_time_dependent_potassium_current           = CSlow_time_dependent_potassium_current()
    c_fast_sodium_current                             = CFast_sodium_current()
    c_sodium_background_current                       = CSodium_background_current()
    c_l_type_ca_current                               = CL_type_ca_current()
    c_calcium_background_current                      = CCalcium_background_current()
    c_transient_outward_current                       = CTransient_outward_current()
    c_sodium_potassium_pump_current                   = CSodium_potassium_pump_current()
    c_sodium_calcium_exchanger_current                = CSodium_calcium_exchanger_current()
    c_potassium_pump_current                          = CPotassium_pump_current()
    c_calcium_dynamics                                = CCalcium_dynamics()
    c_sodium_dynamics                                 = CSodium_dynamics()
    c_potassium_dynamics                              = CPotassium_dynamics()
    engine = Engine()

#
# Update function (rhs function, takes a single step)
#
def update(stepSize):
    """ Calculates all derivatives, update state, advances time """
    engine.update()
    c_membrane.V                                          += stepSize * c_membrane.d_v
    c_rapid_time_dependent_potassium_current_xr1_gate.Xr1 += stepSize * c_rapid_time_dependent_potassium_current_xr1_gate.d_xr1
    c_rapid_time_dependent_potassium_current_xr2_gate.Xr2 += stepSize * c_rapid_time_dependent_potassium_current_xr2_gate.d_xr2
    c_slow_time_dependent_potassium_current_xs_gate.Xs    += stepSize * c_slow_time_dependent_potassium_current_xs_gate.d_xs
    c_fast_sodium_current_m_gate.m                        += stepSize * c_fast_sodium_current_m_gate.d_m
    c_fast_sodium_current_h_gate.h                        += stepSize * c_fast_sodium_current_h_gate.d_h
    c_fast_sodium_current_j_gate.j                        += stepSize * c_fast_sodium_current_j_gate.d_j
    c_l_type_ca_current_d_gate.d                          += stepSize * c_l_type_ca_current_d_gate.d_d
    c_l_type_ca_current_f_gate.f                          += stepSize * c_l_type_ca_current_f_gate.d_f
    c_l_type_ca_current_f2_gate.f2                        += stepSize * c_l_type_ca_current_f2_gate.d_f2
    c_l_type_ca_current_fcass_gate.fCass                  += stepSize * c_l_type_ca_current_fcass_gate.d_fcass
    c_transient_outward_current_s_gate.s                  += stepSize * c_transient_outward_current_s_gate.d_s
    c_transient_outward_current_r_gate.r                  += stepSize * c_transient_outward_current_r_gate.d_r
    c_calcium_dynamics.Ca_i                               += stepSize * c_calcium_dynamics.d_ca_i
    c_calcium_dynamics.Ca_SR                              += stepSize * c_calcium_dynamics.d_ca_sr
    c_calcium_dynamics.Ca_ss                              += stepSize * c_calcium_dynamics.d_ca_ss
    c_calcium_dynamics.R_prime                            += stepSize * c_calcium_dynamics.d_r_prime
    c_sodium_dynamics.Na_i                                += stepSize * c_sodium_dynamics.d_na_i
    c_potassium_dynamics.K_i                              += stepSize * c_potassium_dynamics.d_k_i

#
# State vector returning function
#
def state():
    """ Returns the state vector """
    return [c_membrane.V,
        c_rapid_time_dependent_potassium_current_xr1_gate.Xr1,
        c_rapid_time_dependent_potassium_current_xr2_gate.Xr2,
        c_slow_time_dependent_potassium_current_xs_gate.Xs,
        c_fast_sodium_current_m_gate.m,
        c_fast_sodium_current_h_gate.h,
        c_fast_sodium_current_j_gate.j,
        c_l_type_ca_current_d_gate.d,
        c_l_type_ca_current_f_gate.f,
        c_l_type_ca_current_f2_gate.f2,
        c_l_type_ca_current_fcass_gate.fCass,
        c_transient_outward_current_s_gate.s,
        c_transient_outward_current_r_gate.r,
        c_calcium_dynamics.Ca_i,
        c_calcium_dynamics.Ca_SR,
        c_calcium_dynamics.Ca_ss,
        c_calcium_dynamics.R_prime,
        c_sodium_dynamics.Na_i,
        c_potassium_dynamics.K_i]

def set_state(y):
    c_membrane.V = y[0]
    c_rapid_time_dependent_potassium_current_xr1_gate.Xr1 = y[1]
    c_rapid_time_dependent_potassium_current_xr2_gate.Xr2 = y[2]
    c_slow_time_dependent_potassium_current_xs_gate.Xs = y[3]
    c_fast_sodium_current_m_gate.m = y[4]
    c_fast_sodium_current_h_gate.h = y[5]
    c_fast_sodium_current_j_gate.j = y[6]
    c_l_type_ca_current_d_gate.d = y[7]
    c_l_type_ca_current_f_gate.f = y[8]
    c_l_type_ca_current_f2_gate.f2 = y[9]
    c_l_type_ca_current_fcass_gate.fCass = y[10]
    c_transient_outward_current_s_gate.s = y[11]
    c_transient_outward_current_r_gate.r = y[12]
    c_calcium_dynamics.Ca_i = y[13]
    c_calcium_dynamics.Ca_SR = y[14]
    c_calcium_dynamics.Ca_ss = y[15]
    c_calcium_dynamics.R_prime = y[16]
    c_sodium_dynamics.Na_i = y[17]
    c_potassium_dynamics.K_i = y[18]

def save_state():
    return state().copy()

def load_state(y):
    set_state(y)

#
# State vector printing function
#
def print_state():
    """ Prints the current state to the screen """

    f = "{:<51}  {:<20}  {:<20}"
    print("-"*80)
    print(f.format("Name", "State value", "Derivative"))
    f = "{: <51}  {:< 20.13e}  {:< 20.13e}"
    print(f.format("membrane.V", c_membrane.V, c_membrane.d_v))
    print(f.format("rapid_time_dependent_potassium_current_Xr1_gate.Xr1", c_rapid_time_dependent_potassium_current_xr1_gate.Xr1, c_rapid_time_dependent_potassium_current_xr1_gate.d_xr1))
    print(f.format("rapid_time_dependent_potassium_current_Xr2_gate.Xr2", c_rapid_time_dependent_potassium_current_xr2_gate.Xr2, c_rapid_time_dependent_potassium_current_xr2_gate.d_xr2))
    print(f.format("slow_time_dependent_potassium_current_Xs_gate.Xs", c_slow_time_dependent_potassium_current_xs_gate.Xs, c_slow_time_dependent_potassium_current_xs_gate.d_xs))
    print(f.format("fast_sodium_current_m_gate.m", c_fast_sodium_current_m_gate.m, c_fast_sodium_current_m_gate.d_m))
    print(f.format("fast_sodium_current_h_gate.h", c_fast_sodium_current_h_gate.h, c_fast_sodium_current_h_gate.d_h))
    print(f.format("fast_sodium_current_j_gate.j", c_fast_sodium_current_j_gate.j, c_fast_sodium_current_j_gate.d_j))
    print(f.format("L_type_Ca_current_d_gate.d", c_l_type_ca_current_d_gate.d, c_l_type_ca_current_d_gate.d_d))
    print(f.format("L_type_Ca_current_f_gate.f", c_l_type_ca_current_f_gate.f, c_l_type_ca_current_f_gate.d_f))
    print(f.format("L_type_Ca_current_f2_gate.f2", c_l_type_ca_current_f2_gate.f2, c_l_type_ca_current_f2_gate.d_f2))
    print(f.format("L_type_Ca_current_fCass_gate.fCass", c_l_type_ca_current_fcass_gate.fCass, c_l_type_ca_current_fcass_gate.d_fcass))
    print(f.format("transient_outward_current_s_gate.s", c_transient_outward_current_s_gate.s, c_transient_outward_current_s_gate.d_s))
    print(f.format("transient_outward_current_r_gate.r", c_transient_outward_current_r_gate.r, c_transient_outward_current_r_gate.d_r))
    print(f.format("calcium_dynamics.Ca_i", c_calcium_dynamics.Ca_i, c_calcium_dynamics.d_ca_i))
    print(f.format("calcium_dynamics.Ca_SR", c_calcium_dynamics.Ca_SR, c_calcium_dynamics.d_ca_sr))
    print(f.format("calcium_dynamics.Ca_ss", c_calcium_dynamics.Ca_ss, c_calcium_dynamics.d_ca_ss))
    print(f.format("calcium_dynamics.R_prime", c_calcium_dynamics.R_prime, c_calcium_dynamics.d_r_prime))
    print(f.format("sodium_dynamics.Na_i", c_sodium_dynamics.Na_i, c_sodium_dynamics.d_na_i))
    print(f.format("potassium_dynamics.K_i", c_potassium_dynamics.K_i, c_potassium_dynamics.d_k_i))

#
# Test step function
#
def test_step():
    """ Calculates and prints the initial derivatives """
    init()
    engine.update()
    print_state()

#
# Pacing
#
class Protocol:
    """ Holds an ordered set of ProtocolEvent objects """
    def __init__(self):
        super().__init__()
        self.head = None
    def add(self, e):
        """ Schedules an event """
        if self.head is None:
            self.head = e
            return
        if e.start < self.head.start:
            e.next = self.head
            self.head = e
            return
        f = self.head
        while (f.next is not None) and (e.start > f.next.start):
            f = f.next
        e.next = f.next
        f.next = e
    def pop(self):
        """ Returns the next event """
        e = self.head
        if self.head is not None:
            self.head = self.head.next
        return e


class ProtocolEvent:
    def __init__(self, level, start, duration, period=0, multiplier=0):
        super().__init__()
        self.level = float(level)
        self.start = float(start)
        self.duration = float(duration)
        if self.duration <= 0:
            raise Exception('Duration must be greater than zero')
        self.period = float(period)
        if self.period < 0:
            raise Exception('multiplier must be zero or greater')
        self.multiplier = int(multiplier)
        if self.multiplier < 0:
            raise Exception('Multiplier must be zero or greater')
        if self.period == 0 and self.multiplier > 0:
            raise Exception('Non-periodic event cannot occur more than once')
        self.next = None


def pacing_protocol():
    pacing = Protocol()
    pacing.add(ProtocolEvent(1.0, 100.0, 0.5, 1000.0, 0))
    return pacing

from scipy.integrate import solve_ivp
import numpy as np

def beat(tmin=0, tmax=1000, dt_out=1.0):
    def rhs(t, y):
        (c_membrane.V,
         c_rapid_time_dependent_potassium_current_xr1_gate.Xr1,
         c_rapid_time_dependent_potassium_current_xr2_gate.Xr2,
         c_slow_time_dependent_potassium_current_xs_gate.Xs,
         c_fast_sodium_current_m_gate.m,
         c_fast_sodium_current_h_gate.h,
         c_fast_sodium_current_j_gate.j,
         c_l_type_ca_current_d_gate.d,
         c_l_type_ca_current_f_gate.f,
         c_l_type_ca_current_f2_gate.f2,
         c_l_type_ca_current_fcass_gate.fCass,
         c_transient_outward_current_s_gate.s,
         c_transient_outward_current_r_gate.r,
         c_calcium_dynamics.Ca_i,
         c_calcium_dynamics.Ca_SR,
         c_calcium_dynamics.Ca_ss,
         c_calcium_dynamics.R_prime,
         c_sodium_dynamics.Na_i,
         c_potassium_dynamics.K_i) = y

        engine.time = t
        engine.update()

        return np.array([
            c_membrane.d_v,
            c_rapid_time_dependent_potassium_current_xr1_gate.d_xr1,
            c_rapid_time_dependent_potassium_current_xr2_gate.d_xr2,
            c_slow_time_dependent_potassium_current_xs_gate.d_xs,
            c_fast_sodium_current_m_gate.d_m,
            c_fast_sodium_current_h_gate.d_h,
            c_fast_sodium_current_j_gate.d_j,
            c_l_type_ca_current_d_gate.d_d,
            c_l_type_ca_current_f_gate.d_f,
            c_l_type_ca_current_f2_gate.d_f2,
            c_l_type_ca_current_fcass_gate.d_fcass,
            c_transient_outward_current_s_gate.d_s,
            c_transient_outward_current_r_gate.d_r,
            c_calcium_dynamics.d_ca_i,
            c_calcium_dynamics.d_ca_sr,
            c_calcium_dynamics.d_ca_ss,
            c_calcium_dynamics.d_r_prime,
            c_sodium_dynamics.d_na_i,
            c_potassium_dynamics.d_k_i,
        ])

    y0 = state()
    t_eval = np.arange(tmin, tmax + dt_out, dt_out)

    print(f"Starting integration with solve_ivp, {tmax} ms")

    sol = solve_ivp(rhs, (tmin, tmax), y0,
                    method="BDF", t_eval=t_eval,
                    rtol=1e-6, atol=1e-9, max_step=0.5)

    log = list(zip(sol.t, sol.y.T))

    print("100% done")
    print("t =", sol.t[-1])
    return log
