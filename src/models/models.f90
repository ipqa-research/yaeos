module yaeos__models
   !! # Thermodynamic model constructors and interfaces
   !! Public EOS and excess-Gibbs models available from the library.
   !!
   !! # Description
   !! On `yaeos` there are implemented a series of both residual Helmholtz
   !! energy (\(A_r\)) and excess Gibbs energy (\(G^E\)) models.
   !!
   !! This module takes all the relevant procedures and derived types
   !! related to them.
   !!
   !! - Residual Helmholtz model base type `ArModel` base derived type
   !!   that provides the basic structure that a residual Helmholtz model
   !!   should provide.
   !! - **Cubic Equations of state**:
   !!    - `AlphaFunction` type
   !!    - `CubicEos` type that extends `ArModel` to use a generic
   !!      two-parameter EoS. Implemented models that use this type can be
   !!      seen at [[yaeos__models_ar_cubic_implementations(module)]]
   !!    - `QMR` (Quadratic Mixing Rule) type: extensible derived type that
   !!       defaults to classic vdW mixing rules.
   !!    - `MHV` (Modified Huron-Vidal) type: Michelsen's first-order modified
   !!       Huron-Vidal mixing rule.
   !!    - `HV` (Huron-Vidal) type: Huron-Vidal mixing rule.
   !!    - `sDDLC` (segmented Density Dependent Local Composition) type:
   !!       mixing rule proposed by Cismondi and Mollerup, including volume as
   !!       a dependence of the mixture's attractive parameter.
   !! - **GERG2008 Equation of State**:
   !!    - GERG2008 multifluid equation of state
   !! - **SAFT Equations of State**:
   !!    - PC-SAFT equation of state
   !!
   !! `ArModel` describes residual Helmholtz EOS models, while `GeModel`
   !! describes excess-Gibbs activity models. Constructors initialize concrete
   !! types with component data and model parameters.
   !!
   !! # Examples
   !! ```fortran
   !! model = PengRobinson76(Tc, Pc, omega)
   !! ge = NRTL(A, B, alpha)
   !! ```

   ! Base model structure
   use yaeos__models_base, only: BaseModel

   ! Residual Helmholtz Models
   use yaeos__models_ar, only: ArModel, size
   use yaeos__models_ar_volume_translated, only: VolumeTranslatedModel
   use yaeos__models_ar_volume_translations_constant, only: ConstantVolumeTranslation
   use yaeos__models_ar_volume_translations_linear, only: LinearVolumeTranslation
   use yaeos__models_ar_volume_translations_ji_lempe, only: JiLempeVolumeTranslation

   ! GERG2008
   use yaeos__models_ar_gerg2008, only: &
      Gerg2008, Gerg2008Binary, G2008Components, gerg_2008

   ! PC-SAFT Models
   use yaeos__models_ar_saft_pcsaft, only: &
      PcSaft, init_pcsaft

   ! Cubic EoS models
   use yaeos__models_ar_genericcubic, only: &
      CubicEoS, GenericCubic_Ar, AlphaFunction, CubicMixRule

   ! Alpha functions
   use yaeos__models_ar_cubic_alphas

   ! Mixing Rules
   use yaeos__models_ar_cubic_quadratic_mixing
   use yaeos__models_ar_cubic_cubic_mixing
   use yaeos__models_cubic_mixing_rules_huron_vidal
   use yaeos__models_ar_cubic_mixing_sddlc

   ! Implemented models
   use yaeos__models_ar_cubic_implementations

   ! Ge Models
   use yaeos__models_ge, only: GeModel

   ! Implemented models
   use yaeos__models_ge_implementations

end module yaeos__models
