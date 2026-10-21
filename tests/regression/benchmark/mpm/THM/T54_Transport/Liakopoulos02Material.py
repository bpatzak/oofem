import os
from turtle import mode
import oofempy
import math
import numpy as np # Added required import for Castro-Macosko exp()

class MyMaterial:
    def __init__(self):
        # =====================================================================
        # PRESERVED ISOTHERMAL LIAKOPOULOS PARAMETERS
        # =====================================================================
        self.E = 1.3e6       
        self.nu = 0.3        
        self.rho_w = 1000.0  
        self.rho_a = 1.2     
        self.g = 9.81        
        self.k = 4.5e-13     
        self.mu_w = 1.0e-3   
        self.mu_a = 1.8e-5   
        self._lambda = 3.0   
        self.n = 0.2975      
        self.K_w = 2.0e9     
        self.K_a = 0.1e6     
        self.K_s = 1.0e12    
        self.alpha = 1.0     
        self.k_ij_min = 1.e-3  

        # =====================================================================
        # NEW NON-ISOTHERMAL / THERMAL PARAMETERS
        # =====================================================================
        self.beta_s = 1.0e-5  
        self.beta_w = 2.1e-4  
        self.beta_a = 3.4e-3  
        self.rho_s = 2650.0   
        self.Cp_s = 800.0     
        self.Cp_w = 4184.0    
        self.Cp_a = 1005.0    
        self.lambda_eff_val = 1.5  

    def hasMaterialModeCapability(self, mode):
        return mode == oofempy.MaterialMode._3dMat

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        if (mode == oofempy.MatResponseMode.TangentStiffness or mode == oofempy.MatResponseMode.SecantStiffness):
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E 
            return ans
        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_1: 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sw  
            return ans
        elif mode == oofempy.MatResponseMode.EffectiveStressParameter_2:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = Sa
            return ans
        elif mode == oofempy.MatResponseMode.Permeability:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            T_val = tempStateDict["T"] 
            rho_w_T = self.rho_w * (1.0 - self.beta_w * (T_val - 293.15))
            mu_w_T = 2.1e-6 * math.exp(1808.5 / T_val)
            k_rw = 1.0 - 2.207 * (1 - Sw)**1.0121
            k_rw = k_rw + self.k_ij_min  
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / mu_w_T * k_rw  
            return ans
        elif mode == oofempy.MatResponseMode.Permeability_2:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            T_val = tempStateDict["T"]
            rho_a_T = self.rho_a * (1.0 - self.beta_a * (T_val - 293.15))
            k_ra = ((1 - Sw)**2) * (1 - Sw**((2 + 3 * self._lambda) / self._lambda))
            k_ra = k_ra + self.k_ij_min
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / self.mu_a * k_ra  
            return ans
        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_11: 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            cww = ((self.alpha - self.n) / self.K_s) * Sw**2 + (self.n / self.K_w) * Sw + self.n * Cc + 1.0e-6
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cww  
            return ans
        elif mode == oofempy.MatResponseMode.CompressibilityCoefficient_22:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            caa = ((self.alpha - self.n) / self.K_s) * Sa**2 + (self.n / self.K_a) * Sa + self.n * Cc + 1.0e-6
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = caa  
            return ans
        elif (mode == oofempy.MatResponseMode.CompressibilityCoefficient_12) or (mode == oofempy.MatResponseMode.CompressibilityCoefficient_21): 
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            Cc = abs(-0.10152 * 2.4279 * ((pc / (self.rho_w * self.g))**1.4279) * (1 / (self.rho_w * self.g)))
            cwa = ((self.alpha - self.n) / self.K_s) * Sw * Sa - self.n * Cc
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = cwa 
            return ans
        elif mode == 41: 
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E * self.beta_s  
            return ans
        elif mode == 42:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            c1T = -((self.alpha - self.n) / self.K_s) * Sw * self.beta_s + self.n * Sw * self.beta_w
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = c1T
            return ans
        elif mode == 43:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            c2T = -((self.alpha - self.n) / self.K_s) * Sa * self.beta_s + self.n * Sa * self.beta_a
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = c2T
            return ans
        elif mode == 44:  
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            rho_cp_mix = ((1.0 - self.n) * self.rho_s * self.Cp_s + 
                          self.n * Sw * self.rho_w * self.Cp_w + 
                          self.n * Sa * self.rho_a * self.Cp_a)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = rho_cp_mix
            return ans
        elif mode == 45:  
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.lambda_eff_val  
            return ans
        elif mode == 50:  
            ans = oofempy.FloatMatrix(1, 1)
            caa_true = self.giveCharacteristicMatrix(oofempy.MatResponseMode.CompressibilityCoefficient_22, gp, tStep, stateDict, tempStateDict)[0, 0]
            ans[0, 0] = caa_true + 1.0e-6 
            return ans
        elif mode == 51:  
            ans = oofempy.FloatMatrix(1, 1)
            cww_true = self.giveCharacteristicMatrix(oofempy.MatResponseMode.CompressibilityCoefficient_11, gp, tStep, stateDict, tempStateDict)[0, 0]
            ans[0, 0] = cww_true + 1.0e-6
            return ans
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))

    def giveStateVariableIDs(self, mmode):
        # Layout of the generalized state pushed to updateTempState, in packing order:
        # strain, fluid #1 pressure, fluid #2 pressure, temperature
        return [(oofempy.FieldType.FT_Displacements, oofempy.StateOperator.SO_SymmetricGradient),
                (oofempy.FieldType.FT_Pressure, oofempy.StateOperator.SO_Value),
                (oofempy.FieldType.FT_Pressure2, oofempy.StateOperator.SO_Value),
                (oofempy.FieldType.FT_Temperature, oofempy.StateOperator.SO_Value)]

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        # Called once per integration point and iteration, before any query:
        # decompose the state and do all the constitutive work here, caching the results
        strain = stateVector[0]
        p1 = stateVector[1]
        p2 = stateVector[2]
        T = stateVector[3]
        Sw, Sa, pc = self.getSaturations(p1, p2)
        tempStateDict["strain"] = strain
        tempStateDict["p1"] = p1
        tempStateDict["p2"] = p2
        tempStateDict["T"] = T
        tempStateDict["Sw"] = Sw
        tempStateDict["Sa"] = Sa
        tempStateDict["pc"] = pc
        tempStateDict["stress"] = self.computeStress(strain, T)

    def computeStress(self, strain, T):
        # Thermo-elastic effective stress, with the thermal strain measured from the 293.15 K strain-free state
        dT = T - 293.15
        return (strain - self.beta_s * dT) * self.E

    def giveCharacteristicVector(self, mode, gp, tStep, stateDict, tempStateDict):
        # Pure read of the state cached by updateTempState
        if mode == oofempy.MatResponseMode.Stress:
            stress = oofempy.FloatArray(1)
            stress[0] = tempStateDict["stress"]
            return stress
        else:
            ans = oofempy.FloatArray(1)
            ans[0] = 1.0
            return ans

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        if mode == oofempy.MatResponseMode.MassDensity_1:  
            return self.rho_w
        elif mode == oofempy.MatResponseMode.MassDensity_2: 
            return self.rho_a
        elif mode == 46:  
            return 0.0    
        elif mode == 47:  
            T_val = tempStateDict["T"]
            rho_w_T = self.rho_w * (1.0 - self.beta_w * (T_val - 293.15))
            return rho_w_T * self.Cp_w
        elif mode == 48:  
            T_val = tempStateDict["T"]
            rho_a_T = self.rho_a * (1.0 - self.beta_a * (T_val - 293.15))
            return rho_a_T * self.Cp_a
        else:
            raise ValueError("Unsupported material response mode: {}".format(mode))
        
    def getSaturations(self, pw, pa):
        diff = pa - pw
        epsilon = 1.0  
        pc = 0.5 * (diff + (diff**2 + epsilon)**0.5)
        Sw = 1.0 - 0.10152 * (pc / (self.rho_w * self.g)) ** 2.4279 
        Sw = max(0.0, min(1.0, Sw)) 
        Sa = 1.0 - Sw 
        return Sw, Sa, pc

# =============================================================================
# BENCHMARK OVERRIDE CLASS
# =============================================================================

class AboustitMaterial(MyMaterial):
    def __init__(self):
        super().__init__()
        self.E = 12857.14e6       
        self.nu = 0.4             
        self.alpha_T = 0.7e-6     
        self.beta_w = 0.0         
        self.beta_a = 0.0         
        self.beta_s = 0.9e-6
        self.k = 3.63e-15  # volumetric Darcy mobility k/mu_w: c_v = k/mu_w * M_c = 0.10 m^2/s
        self.n = 0.3
        self.alpha = 1.0          
        self.K_w = 1.0e15         
        self.K_s = 1.0e15         
        self.lambda_eff_val = 1.5 
        self.rho_w = 1000.0       
        self.Cp_w = 0.3        
        self.rho_s = 2500.0       
        self.Cp_s = 0.12       

    def computeStress(self, strain, T):
        dT = T - 293.15
        return strain * self.E - self.E * self.alpha_T * dT

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode) 
        if mode_int == 41:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.E * self.alpha_T 
            return ans
        elif mode_int == 42 or mode_int == 38:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = -self.beta_s 
            return ans
        elif mode_int == 43 or mode_int == 39:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = 0.0 
            return ans
        elif mode_int == 31:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.alpha
            return ans
        elif mode_int == 32:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = 0.0
            return ans
        elif mode_int == 33 or mode_int == 36:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = 1.0e-13
            return ans
        elif mode_int == 19:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / 1.0e-3
            return ans
        elif mode_int == 37:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k / self.mu_a * getattr(self, 'k_ij_min', 1.0e-3)
            return ans
        elif mode_int == 44:
            rho_cp_mix = ((1.0 - self.n) * self.rho_s * self.Cp_s + 
                          self.n * 1.0 * self.rho_w * self.Cp_w) 
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = rho_cp_mix
            return ans
        elif mode_int == 45:
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.lambda_eff_val
            return ans
        return super().giveCharacteristicMatrix(mode, gp, tStep, stateDict, tempStateDict)

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        if mode_int == 38 or mode_int == 39 or mode_int == 47 or mode_int == 48:    
            return 0.0
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)

    def getSaturations(self, pw, pa):
        return 1.0, 0.0, 0.0

# =============================================================================
# TASK 5.3 VALIDATION OVERRIDE CLASS (PURE DIFFUSION)
# =============================================================================

class Task53DiffusionMaterial(AboustitMaterial):
    def __init__(self):
        super().__init__()
        self.D1 = 1.0e-3  # Water
        self.D2 = 1.0e-3  # Ethanol

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        if mode_int == 60:
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.n * Sw
            return ans
        elif mode_int == 61:
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.n * Sw * self.D1
            return ans
        elif mode_int == 62:
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.n * Sw * self.D2
            return ans
        return super().giveCharacteristicMatrix(mode, gp, tStep, stateDict, tempStateDict)

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        if mode_int == 63 or mode_int == 64:
            return 0.0 
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)


# =============================================================================
# TASK 5.3 VALIDATION OVERRIDE CLASS (REACTION KINETICS)
# =============================================================================

class Task53ReactionMaterial(Task53DiffusionMaterial):
    def __init__(self):
        super().__init__()

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        super().updateTempState(stateVector, gp, tStep, stateDict, tempStateDict)
        # The reaction advances from the equilibrated degree of conversion, once per push
        self.updateReactionKinetics(tStep, stateDict, tempStateDict)

    def updateReactionKinetics(self, tStep, stateDict, tempStateDict):
        dt = tStep.giveTimeIncrement()
        alpha_old = stateDict.get("alpha", 0.0)
        
        k1 = 1.0e-4 
        k2 = 1.0e-3 
        
        rate = (k1 + k2 * alpha_old) * (1.0 - alpha_old)
        alpha_new = alpha_old + rate * dt
        
        if alpha_new > 1.0:
            alpha_new = 1.0
            rate = 0.0
            
        tempStateDict["alpha"] = alpha_new
        tempStateDict["d_alpha_dt"] = rate
        return rate

    def calculate_resin_viscosity(self, T, alpha):
        mu_inf = 1.0e-5
        E_a = 40000.0
        R = 8.314
        alpha_gel = 0.50
        A = 1.0
        B = 1.5
        max_viscosity = 1.0e9 
        
        if alpha >= alpha_gel:
            return max_viscosity
            
        thermal_component = mu_inf * np.exp(E_a / (R * T))
        thickening_component = (alpha_gel / (alpha_gel - alpha)) ** (A + B * alpha)
        
        mu = thermal_component * thickening_component
        return min(mu, max_viscosity)

    def calculate_vapor_pressure(self, T_kelvin, solvent_type):
        T_c = T_kelvin - 273.15
        
        if solvent_type == 'water':
            A, B, C = 8.07131, 1730.63, 233.426
        elif solvent_type == 'ethanol':
            A, B, C = 8.20417, 1642.89, 230.300
        else:
            return 0.0
            
        exponent = A - (B / (C + T_c))
        P_mmHg = 10.0 ** exponent
        P_Pa = P_mmHg * 133.322
        return P_Pa

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        if mode_int == 63:
            rate = tempStateDict["d_alpha_dt"]
            Sw, Sa, pc = tempStateDict["Sw"], tempStateDict["Sa"], tempStateDict["pc"]
            bulk_resin_mass = self.n * Sw * self.rho_w
            
            f_water = 0.05
            R1 = rate * bulk_resin_mass * f_water
            return R1
        elif mode_int == 64:
            return 0.0 
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)

# =============================================================================
# TASK 5.4 MULTIPHASE VAPORIZATION OVERRIDE CLASS
# =============================================================================

# =============================================================================
# TASK 5.4 MULTIPHASE VAPORIZATION OVERRIDE CLASS
# =============================================================================

class Task54MultiphaseMaterial(Task53ReactionMaterial):
    def __init__(self):
        super().__init__()
        self.k_vap = 1.0e-8  # Mass transfer coefficient [kg/(Pa*s)]
        self.E = 8.5e5       # Softened skeleton: wet prepreg stiffness (850 kPa)

    def getSaturations(self, pw, pa):
        # Dalton's partial pressure approach for foaming resin
        return 1.0, 1.0, 0.0

    def updateTempState(self, stateVector, gp, tStep, stateDict, tempStateDict):
        self.updateReactionKinetics(tStep, stateDict, tempStateDict)
        
        # Safely unpack the padded 3D state vector using forward indices
        strain = stateVector[0]
        if len(stateVector) >= 9:
            p1 = stateVector[6]
            p2 = stateVector[7]
            T  = stateVector[8]
        else:
            p1 = stateVector[1]
            p2 = stateVector[2]
            T  = stateVector[3]
            
        tempStateDict["strain"] = strain
        tempStateDict["p1"] = p1
        tempStateDict["p2"] = p2
        tempStateDict["T"] = T
        
        Sw, Sa, pc = self.getSaturations(p1, p2)
        tempStateDict["Sw"] = Sw
        tempStateDict["Sa"] = Sa
        tempStateDict["pc"] = pc
        
        dT = float(T[0]) if hasattr(T, '__len__') else float(T)
        tempStateDict["stress"] = (strain - self.beta_s * (dT - 293.15)) * self.E

    def giveCharacteristicMatrix(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        if mode_int == 31: 
            ans = oofempy.FloatMatrix(1, 1); ans[0, 0] = self.alpha * tempStateDict.get("Sw", 1.0); return ans
        elif mode_int == 32: 
            ans = oofempy.FloatMatrix(1, 1); ans[0, 0] = self.alpha * tempStateDict.get("Sa", 1.0); return ans
        elif mode_int == 33: 
            ans = oofempy.FloatMatrix(1, 1); ans[0, 0] = 1.0e-9; return ans
        elif mode_int == 36: 
            ans = oofempy.FloatMatrix(1, 1); ans[0, 0] = (self.n * tempStateDict.get("Sa", 1.0)) / self.K_a; return ans
        # --- NEW: Analytical Jacobian Tangent to stabilize the boiling cutoff ---
        elif mode_int == 66:
            T_obj = tempStateDict["T"]
            T_val = float(T_obj[0]) if hasattr(T_obj, '__len__') else float(T_obj)
            alpha = tempStateDict.get("alpha", 0.0)
            mu_resin = self.calculate_resin_viscosity(T_val, alpha)
            ans = oofempy.FloatMatrix(1, 1)
            ans[0, 0] = self.k_vap / mu_resin
            return ans
        
        return super().giveCharacteristicMatrix(mode, gp, tStep, stateDict, tempStateDict)

    def giveCharacteristicValue(self, mode, gp, tStep, stateDict, tempStateDict):
        mode_int = int(mode)
        
        if mode_int in [63, 64, 65]:
            T_obj = tempStateDict["T"]
            p2_obj = tempStateDict["p2"]
            
            T_val = float(T_obj[0]) if hasattr(T_obj, '__len__') else float(T_obj)
            p2_val = float(p2_obj[0]) if hasattr(p2_obj, '__len__') else float(p2_obj)
            
            rate = tempStateDict["d_alpha_dt"]
            alpha = tempStateDict["alpha"]
            
            bulk_resin_mass = self.n * self.rho_w
            mu_resin = self.calculate_resin_viscosity(T_val, alpha)
            
            P_vap_water = self.calculate_vapor_pressure(T_val, 'water')
            P_vap_ethanol = self.calculate_vapor_pressure(T_val, 'ethanol')

            # NEW: Hyperbolic Tangent Smoothing prevents Newton-Raphson cutoff divergence
            # It provides a smooth 1000 Pa deceleration ramp as pressure approaches boiling
            delta_P_water = P_vap_water - p2_val
            smooth_cutoff_water = 0.5 * (1.0 + math.tanh(delta_P_water / 1000.0))
            m_dot_water = (self.k_vap / mu_resin) * delta_P_water * smooth_cutoff_water
                
            delta_P_ethanol = P_vap_ethanol - p2_val
            smooth_cutoff_ethanol = 0.5 * (1.0 + math.tanh(delta_P_ethanol / 1000.0))
            m_dot_ethanol = (self.k_vap / mu_resin) * delta_P_ethanol * smooth_cutoff_ethanol
            
            if mode_int == 63: return rate * bulk_resin_mass * 0.05 - m_dot_water
            elif mode_int == 64: return rate * bulk_resin_mass * 0.12 - m_dot_ethanol
            elif mode_int == 65: return m_dot_water + m_dot_ethanol
        
        return super().giveCharacteristicValue(mode, gp, tStep, stateDict, tempStateDict)
        
# =============================================================================
# OBJECT INSTANTIATION MAPPINGS
# =============================================================================
Liakopoulos02Material = MyMaterial()
AboustitMaterial01 = AboustitMaterial()
Task53DiffusionMaterial01 = Task53DiffusionMaterial()
Task53ReactionMaterial01 = Task53ReactionMaterial()
Task54MultiphaseMaterial01 = Task54MultiphaseMaterial()