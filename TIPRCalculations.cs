using MathNet.Numerics.Distributions;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NMOptimizer;
using Numerics.NET;
using Numerics.NET.Curves;
using Numerics.NET.Curves.Nonlinear;
using Numerics.NET.LinearAlgebra;
using Numerics.NET.Statistics.Multivariate;
using ptaModel.FluidModel;
using ptaModel.FluidModel.Enums;
using ptaPublic;
using ptaPublic.Project_Data.FluidModel;
using ptaPublic.Project_Data.FluidModel.Tuning;
using ptaPublic.Schematic;
using PublicFunctions.Mathematics;
using PublicFunctions.Mathematics;
using System;
using System.CodeDom;
using System.Collections;
using System.Collections.Generic;
using System.Data.SqlTypes;
using System.Diagnostics;
using System.Globalization;
using System.Linq;
using System.Runtime.InteropServices.WindowsRuntime;
namespace WellFlowModel.IPRCalculation
{
    public interface IIPRModel
    {
        /// <summary>
        /// liquid rate of IPR models, Jones model: Pres-Pwf=Cq+Dq^2 , other models Pres-Pwf=Cq
        /// </summary>
        /// <param name="C"> MultiRate Fetkovich Modelparameter: inverse of Productivity index : 1/PI</param>
        /// <param name="n"> MultiRate Fetkovich Model: pressure exponent</param>
        /// <param name="D"> Jones model parameter </param>
        /// <param name="Pwf">flowing well pressure psig</param>
        /// <param name="Pres">reservoir average pressure psig</param>
        /// <returns>liquid rate (STB/D)</returns>
        double LiquidRate(double C, double n, double D, double Pwf, double Pres);
    }
    /// <summary>
    /// liquid rate of IPR models: Jones model: Pres-Pwf=Cq+Dq^2
    /// </summary>
    public class TJonesIPRModel : IIPRModel
    {
        public double LiquidRate(double C, double n, double D, double Pwf, double Pres)
        {
            double delta = C * C + 4 * D * (Pres - Pwf);
            double q = (-1 * C + Math.Sqrt(delta)) / (2 * D);
            if (D < 1e-16) 
            {
                q = (1 / C) * (Pres - Pwf); 
            }
            return q;
        }
    }
    /// <summary>
    /// liquid rate of IPR models, Pres-Pwf=Cq
    /// </summary>
    public class TVogelPientryDarcyIPRModel : IIPRModel
    {
        public double LiquidRate(double C, double n, double D, double Pwf, double Pres)
        {
            return (1 / C) * (Pres - Pwf);
        }
    }
    public class TMultiRateFetkovichIPRModel : IIPRModel
    {
        public double LiquidRate(double Cinv, double n, double D, double Pwf, double Pres)
        {
            return (1/Cinv)*Math.Pow((Math.Pow(Pres,2)- Math.Pow(Pwf,2)) /1000,n);
        }
    }
    public class TSaturationCalculator2Phase
    {
        private readonly IIPRModel _iprModel;

        public TSaturationCalculator2Phase(IIPRModel iprModel)
        {
            _iprModel = iprModel;
        }
        /// <summary>
        /// Calculate fractional flow of water at a given water saturation for 2 phase oil / wate flow
        /// </summary>
        /// <param name="Sw">sater saturation</param>
        /// <param name="well"></param>
        /// <param name="Pwf">flowing well pressure (psig)</param>
        /// <param name="Pres">average reservoir pressur (psig)</param>
        /// <param name="VisOil">oil viscousity (cp)</param>
        /// <param name="VisWater">water viscousity (cp)</param>
        /// <param name="Bo">oil formation volume factor (bbl/STB)</param>
        /// <param name="Bw">water formation volume factor (bbl/STB)</param>
        /// <param name="Co">jones model first parameter for oil phase</param>
        /// <param name="Do">turbulancy coefficient in Jones model for oil phase</param>
        /// <param name="Cw">jones model first parameter for water phase</param>
        /// <param name="Dw">turbulancy coefficient in Jones model for water phase</param>
        /// <param name="Mot">corresponding mobility for Co</param>
        /// <param name="Mwt">corresponding mobility for Cw</param>
        /// <returns>Fractional flow of water</returns>
        /// <exception cref="ArgumentException"></exception>
        public double Fw(double Sw, TWellProperty well,TFluidProperty fluid, double Pwf, double Pres,double n, double Co, double Do, double Cw, double Dw, double Mot, double Mwt)
        {
            double Bo = fluid.Oil.FVF;
            double Bw = fluid.Water.FVF;
            double VisOil = fluid.Oil.Viscosity;
            double VisWater = fluid.Water.Viscosity;
            double Kro = TIPRCalculation.OilRelPerm(well.OilRelativeProperty, well.WaterRelativeProperty, Sw);
            double Krw = TIPRCalculation.WaterRelPerm(well.OilRelativeProperty, well.WaterRelativeProperty, Sw);
            double Mo = Kro / (Bo * VisOil);
            double Mw = Krw / (VisWater * Bw);
            // For models that use C and D (like Jones)
            if (_iprModel is TJonesIPRModel)
            {
                double qWater = _iprModel.LiquidRate(Cw * Mwt / Mw, 0, Dw, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, 0, Do, Pwf, Pres);
                return qWater / (qWater + qOil);
            }
            // For models that use PI (like Vogel)
            else if (_iprModel is TVogelPientryDarcyIPRModel)
            {
                double qWater = _iprModel.LiquidRate(Cw * Mwt / Mw, 0, 0, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, 0, 0, Pwf, Pres);
                return qWater / (qWater + qOil);
            }
            else if (_iprModel is TMultiRateFetkovichIPRModel)
            {
                double qWater = _iprModel.LiquidRate(Cw * Mwt / Mw, n, 0, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, n, 0, Pwf, Pres);
                return qWater / (qWater + qOil);
            }
            else
            {
                throw new ArgumentException("Unsupported IPR model");
            }
        }
        /// <summary>
        /// find an Sw which results in input WaterCut
        /// </summary>
        /// <param name="well"></param>
        /// <param name="WC">watercut in percent format</param>
        /// <param name="VisOil">cp</param>
        /// <param name="VisWater">cp</param>
        /// <param name="p">flowing well pressure, psi</param>
        /// <param name="Pres">aveerage reservoir pressure, psi</param>
        /// <param name="Bo">Oil formation volume factor</param>
        /// <param name="Bw">Water formation volume factor</param>
        /// <param name="Co">jones model first parameter for oil phase</param>
        /// <param name="Do">turbulancy coefficient in Jones model for oil phase</param>
        /// <param name="Cw">jones model first parameter for water phase</param>
        /// <param name="Dw">turbulancy coefficient in Jones model for water phase</param>
        /// <param name="Mot">corresponding mobility for Co</param>
        /// <param name="Mwt">corresponding mobility for Cw</param>
        /// <returns>Water saturation</returns>
        /// <exception cref="ArgumentException"></exception>
        public double WaterSaturation(TWellProperty well, TFluidProperty fluid,double WC, double p, double Pres, double n, double Co, double Do, double Cw, double Dw, double Mot, double Mwt)
        {
            WC = WC / 100;

            double Swmin = well.WaterRelativeProperty.ResidualSaturation + 0.000001;
            double fwmin = Fw(Swmin, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WC;

            double Swmax = 1 - well.OilRelativeProperty.ResidualSaturation - 0.000001;
            double fwmax = Fw(Swmax, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WC;

            double Swmid = (Swmax + Swmin) * 0.5;
            double fwmid = Fw(Swmid, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WC;

            double Sw = 0;

            while (Math.Abs(Swmax - Swmin) > 0.0001)
            {
                Sw = Swmid;
                if (fwmid * fwmin < 0)
                {
                    fwmax = fwmid;
                    Swmax = Swmid;
                    Swmid = (Swmax + Swmin) * 0.5;
                    fwmid = Fw(Swmid, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WC;
                }
                else if (fwmid * fwmax < 0)
                {
                    fwmin = fwmid;
                    Swmin = Swmid;
                    Swmid = (Swmax + Swmin) * 0.5;
                    fwmid = Fw(Swmid, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WC;
                }
                else if (Math.Abs(fwmin) < 0.005)
                {
                    Sw = Swmin;
                    break;
                }
                else if (Math.Abs(fwmax) < 0.005)
                {
                    Sw = Swmax;
                    break;
                }
                else if (Math.Abs(fwmid) < 0.005)
                {
                    Sw = Swmid;
                    break;
                }
                else
                {
                    throw new ArgumentException("Invalid Sw interval");
                }
            }
            return Sw;
        }
    }
    public class TSaturationCalculator3Phase
    {
        private readonly IIPRModel _iprModel;

        public TSaturationCalculator3Phase(IIPRModel iprModel)
        {
            _iprModel = iprModel;
        }

        /// <summary>
        /// Calculates dimensionless Watecut at given oil and water saturation considering gas saturation: fractional flow of water (qw/(qo+qw))
        /// </summary>
        /// <param name="Pwf">flowing well pressure, psi</param>
        /// <param name="Pres">average reservoir pressure, psi</param>
        /// <param name="VisOil">oil viscousity, cp</param>
        /// <param name="VisWater">water viscoussity, cp</param>
        /// <param name="Bo"></param>
        /// <param name="Bw"></param>
        /// <param name="Co"></param>
        /// <param name="Do"></param>
        /// <param name="Cw"></param>
        /// <param name="Dw"></param>
        /// <param name="Mot"></param>
        /// <param name="Mwt"></param>
        /// <returns>dimensionless Watecut at given oil and water saturation</returns>
        /// <exception cref="ArgumentException"></exception>
        public double Fw(double Sw, double So, TWellProperty well, TFluidProperty fluid, double Pwf, double Pres, double n, double Co, double Do, double Cw, double Dw, double Mot, double Mwt)
        {
            double Bo = fluid.Oil.FVF;
            double Bw = fluid.Water.FVF;
            double VisOil = fluid.Oil.Viscosity;
            double VisWater = fluid.Water.Viscosity;
            double Kro = TIPRCalculation.OilRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, So);
            double Krw = TIPRCalculation.WaterRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, Sw);
            double Mo = Kro / (Bo * VisOil);
            double Mw = Krw / (VisWater * Bw);
            // For models that use D (like Jones)
            if (_iprModel is TJonesIPRModel)
            {
                double qWater = _iprModel.LiquidRate(Cw * Mwt / Mw, 0, Dw, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, 0, Do, Pwf, Pres);
                return qWater / (qWater + qOil);
            }
            // For models that use Pb (like Vogel)
            else if (_iprModel is TVogelPientryDarcyIPRModel)
            {
                double qWater = _iprModel.LiquidRate(Cw * Mwt / Mw, 0, 0, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, 0, 0, Pwf, Pres);
                return qWater / (qWater + qOil);
            }
            else if(_iprModel is TMultiRateFetkovichIPRModel) 
            {
                double qWater = _iprModel.LiquidRate(Cw * Mwt / Mw, n, 0, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, n, 0, Pwf, Pres);
                return qWater / (qWater + qOil);
            }
            else
            {
                throw new ArgumentException("Unsupported IPR model");
            }
        }
        
        /// <summary>
        /// Calculates dimensionless GOR (qg/qo) at given oil and water saturation
        /// </summary>
        /// <param name="Sw"></param>
        /// <param name="So"></param>
        /// <param name="well"></param>
        /// <param name="Pwf">psi</param>
        /// <param name="Pres">psi</param>
        /// <param name="VisOil">oil viscousity, cp</param>
        /// <param name="VisGas">gas viscousity, cp</param>
        /// <param name="Bo">oil formation volume factor, bb/STB</param>
        /// <param name="Bg">gas formation volume factor, ft3/scf</param>
        /// <param name="Co"></param>
        /// <param name="Do"></param>
        /// <param name="Cg"></param>
        /// <param name="Dg"></param>
        /// <param name="Mot">corresponding mobility for Co</param>
        /// <param name="Mgt">corresponding mobility for Cg</param>
        /// <returns>dimensionless GOR (qg/qo) at given oil and water saturation</returns>
        /// <exception cref="ArgumentException"></exception>
        public double GOR(double Sw, double So, TWellProperty well,TFluidProperty fluid, double Pwf, double Pres, double n, double Co, double Do, double Cg, double Dg, double Mot, double Mgt)
        {
            double VisOil = fluid.Oil.Viscosity;
            double VisGas = fluid.Gas.Viscosity;
            double Bo = fluid.Oil.FVF;
            double Bg = fluid.Gas.FVF;
            double Sg = 1 - So - Sw;
            if (Sg < well.GasRelativeProperty.ResidualSaturation)
            {
                Sg = well.GasRelativeProperty.ResidualSaturation;
            }
            double Kro = TIPRCalculation.OilRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, So);
            double Krg = TIPRCalculation.WaterRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, Sg);
            double Mo = Kro / (Bo * VisOil);
            double Mg = Krg / (VisGas * Bg);
            double GOR;
            if (_iprModel is TJonesIPRModel)
            {
                double qGas = _iprModel.LiquidRate(Cg * Mgt / Mg, 0, Dg, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, 0, Do, Pwf, Pres);
                GOR = qGas / qOil;
                if (double.IsNaN(GOR))
                {
                    GOR = 1000000000;
                }                
                return qGas / qOil;
            }
            else if (_iprModel is TVogelPientryDarcyIPRModel)
            {
                double qGas = _iprModel.LiquidRate(Cg * Mgt / Mg, 0, 0, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, 0, 0, Pwf, Pres);
                GOR = qGas / qOil;
                if (double.IsNaN(GOR))
                {
                    GOR = 1000000000;
                }                
                return qGas / qOil;
            }
            else if (_iprModel is TMultiRateFetkovichIPRModel)
            {
                double qGas = _iprModel.LiquidRate(Cg * Mgt / Mg, n, 0, Pwf, Pres);
                double qOil = _iprModel.LiquidRate(Co * Mot / Mo, n, 0, Pwf, Pres);
                GOR = qGas / qOil;
                if (double.IsNaN(GOR))
                {
                    GOR = 1000000000;
                }
                return qGas / qOil;
            }
            else
            {
                throw new ArgumentException("Unsupported IPR model");
            }
        }

        /// <summary>
        /// numerical estimation for partial derivative of dimensionless GOR with respect to oil saturation
        /// </summary>
        /// <returns> partial derivative of dimensionless GOR with respect to oil saturation</returns>
        public double dGOR_dSo(double Sw, double So, TWellProperty well,TFluidProperty fluid, double p, double Pres, double n, double Co, double Do, double Cg, double Dg, double Mot, double Mgt)
        {
            double SoPluse = So + 0.005;
            if (So >= 1 - well.GasRelativeProperty.ResidualSaturation - well.WaterRelativeProperty.ResidualSaturation - 0.02)
            {
                SoPluse = So - 0.005;
            }
            double GORPluse = GOR(Sw, SoPluse, well,fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt);
            double GORRef = GOR(Sw, So, well,fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt);
            return (GORPluse - GORRef) / (SoPluse - So);
        }

        /// <summary>
        /// numerical estimation for partial derivative of dimensionless GOR with respect to water saturation
        /// </summary>
        /// <returns> partial derivative of dimensionless GOR with respect to water saturation</returns>
        public double dGOR_dSw(double Sw, double So, TWellProperty well, TFluidProperty fluid, double p, double Pres, double n, double Co, double Do, double Cg, double Dg, double Mot, double Mgt)
        {
            double SwPluse = Sw + 0.005;
            if (Sw >= 1 - well.GasRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation - 0.02)
            {
                SwPluse = Sw - 0.005;
            }
            double GORPluse = GOR(SwPluse, So, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt);
            double GORRef = GOR(Sw, So, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt);
            return (GORPluse - GORRef) / (SwPluse - Sw);
        }

        /// <summary>
        /// numerical estimation for partial derivative of dimensionless WaterCut with respect to water saturation
        /// </summary>
        /// <returns> partial derivative of dimensionless WaterCut</returns>
        public double dWC_dSw(double Sw, double So, TWellProperty well,TFluidProperty fluid, double p, double Pres, double n, double Co, double Do, double Cw, double Dw, double Mot, double Mwt)
        {
            double SwPluse = Sw + 0.005;
            if (Sw >= 1 - well.GasRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation - 0.02)
            {
                SwPluse = Sw * 0.005;
            }
            double WCPluse = Fw(SwPluse, So, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt);
            double WC = Fw(Sw, So, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt);
            return (WCPluse - WC) / (SwPluse - Sw);
        }

        /// <summary>
        /// numerical estimation for partial derivative of dimensionless WaterCut with respect to water saturation
        /// </summary>
        /// <returns> partial derivative of dimensionless WaterCut</returns>
        public double dWC_dSo(double Sw, double So, TWellProperty well,TFluidProperty fluid, double p, double Pres, double n, double Co, double Do, double Cw, double Dw, double Mot, double Mwt)
        {
            double SoPluse = So + 0.005;
            if (So > 1 - well.GasRelativeProperty.ResidualSaturation - well.WaterRelativeProperty.ResidualSaturation - 0.02)
            {
                SoPluse = So - 0.005;
            }
            double WCPluse = Fw(Sw, SoPluse, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt);
            double WC = Fw(Sw, So, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt);
            return (WCPluse - WC) / (SoPluse - So);
        }

        /// <summary>
        /// caculates the water and oil saturations that result in entered WC(percent) and GOR(sct/STB) 
        /// </summary>
        /// <param name="Swi">initial guess for water saturation</param>
        /// <param name="Soi">initial guess for oil saturation</param>
        /// <param name="well"></param>
        /// <param name="WaterCut">percent</param>
        /// <param name="GOR_input">scf/stb</param>
        /// <param name="VisGas">gas viscousity, cp</param>
        /// <param name="VisOil">oil viscousity, cp</param>
        /// <param name="VisWater">water viscousity, cp</param>
        /// <param name="p">flowing well pressure, psi</param>
        /// <param name="Pres">average reservoir pressure, psi</param>
        /// <param name="Bo">oil formation volume factor bbl/STB</param>
        /// <param name="Bw">water formation volume factor bbl/STB</param>
        /// <param name="Bg">gas formation volume factor ft3/SCF</param>
        /// <param name="Co">Jones IPR (Pres-Pwf=Cq+Dq2) first parameter for oil phase</param>
        /// <param name="Do">Jones IPR (Pres-Pwf=Cq+Dq2) second parameter for oil phase</param>
        /// <param name="Cw">Jones IPR (Pres-Pwf=Cq+Dq2) first parameter for water phase</param>
        /// <param name="Dw">Jones IPR (Pres-Pwf=Cq+Dq2) second parameter for water phase</param>
        /// <param name="Cg">Jones IPR (Pres-Pwf=Cq+Dq2) first parameter for gas phase</param>
        /// <param name="Dg">Jones IPR (Pres-Pwf=Cq+Dq2) second parameter for gas phase</param>
        /// <param name="Mot">corresponding mobility for input value of Co</param>
        /// <param name="Mwt">corresponding mobility for input value of Cw</param>
        /// <param name="Mgt">corresponding mobility for input value of Cg</param>
        /// <param name="Sw">estimated water saturation</param>
        /// <param name="So">estimated oil waturation</param>
        public void WaterOilSaturationThreePhase(double Swi, double Soi, TWellProperty well, TFluidProperty fluid,double WaterCut, double GOR_input, double p, double Pres,double n ,double Co, double Do, double Cw, double Dw, double Cg, double Dg, double Mot, double Mwt, double Mgt, out double Sw, out double So)
        {
            double VisGas = fluid.Gas.Viscosity;
            double VisOil = fluid.Oil.Viscosity;
            double VisWater = fluid.Water.Viscosity;
            double Bo = fluid.Oil.FVF;
            double Bw = fluid.Water.FVF;
            double Bg = fluid.Gas.FVF;
            WaterCut = WaterCut / 100;
            double GOR_dimensionless = GOR_input / 5.614583303523215;
            double SwOld = Swi;
            double SoOld = Soi;
            double SgOld = 1 - SoOld - SwOld;
            double Tolerance = 0.001;
            double errorSw, errorWC, errorGOR;
            double error = 1;
            double Swnew = Swi;
            double Sonew = Soi;
            double JacobianDeterminant, WCOld, GOROLd;
            double iteration = 0;

            while (error > Tolerance)
            {
                WCOld = Fw(SwOld, SoOld, well,fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WaterCut;
                GOROLd = GOR(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt) - GOR_dimensionless;
                if (WCOld + GOROLd < 2e-4) 
                {
                    break;
                }
                SgOld = 1 - SwOld - SoOld;
                if (SgOld < well.GasRelativeProperty.ResidualSaturation || SwOld < well.WaterRelativeProperty.ResidualSaturation || SoOld < well.OilRelativeProperty.ResidualSaturation || SoOld > 1 || SwOld > 1)
                {
                    SgOld = well.GasRelativeProperty.ResidualSaturation + 0.01 * iteration * (1 - well.WaterRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation);
                    SwOld = well.WaterRelativeProperty.ResidualSaturation + 0.01 * iteration * (1 - well.GasRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation);
                    SoOld = 1 - SgOld - SwOld;
                }

                double dWCdSw = dWC_dSw(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt);
                double dWCdSo = dWC_dSo(SwOld, SoOld, well,fluid ,p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt);
                double dGORdSo = dGOR_dSo(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt);
                double dGORdSw = dGOR_dSw(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt);
                JacobianDeterminant = dWCdSw * dGORdSo - dWCdSo * dGORdSw;
                WCOld = Fw(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WaterCut;
                GOROLd = GOR(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt) - GOR_dimensionless;
                Swnew = SwOld - (WCOld * dGORdSo - GOROLd * dWCdSo) / JacobianDeterminant;
                Sonew = SoOld - (GOROLd * dWCdSw - WCOld * dGORdSw) / JacobianDeterminant;
                errorSw = (Sonew - SoOld) * (Sonew - SoOld) + (Swnew - SwOld) * (Swnew - SwOld);
                if (WaterCut < 0.1)
                {
                    errorWC = Math.Abs(Fw(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WaterCut);
                }
                else
                {
                    errorWC = Math.Abs(Fw(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cw, Dw, Mot, Mwt) - WaterCut) / WaterCut;
                }
                if (GOR_dimensionless < 0.1)
                {
                    errorGOR = Math.Abs(GOR(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt) - GOR_dimensionless);
                }
                else
                {
                    errorGOR = Math.Abs(GOR(SwOld, SoOld, well, fluid, p, Pres, n, Co, Do, Cg, Dg, Mot, Mgt) - GOR_dimensionless) / GOR_dimensionless;
                }
                error = errorGOR + errorWC + errorSw;
                SwOld = Swnew;
                SoOld = Sonew;
                iteration++;
                if (iteration > 100)
                {
                    break;
                }
            }
            So = Sonew;
            Sw = Swnew;
        }
    }
    public class TRelativePermeabilityCorrection
    {
        private readonly IIPRModel _iprModel;
        public TRelativePermeabilityCorrection(IIPRModel iprModel)
        {
            _iprModel = iprModel;
        }
        public double RelativePermeabilityCorrection(TWellProperty well, TReservoirProperties reservoir, TFluidProperty fluid, TIPRSetting IPRSetting, out double COil, out double CWater, out double Mt, double Do = 0, double Dw = 0, double Dg = 0, double n=0)
        {            
            double VisGas = fluid.Gas.Viscosity;
            double VisOil = fluid.Oil.Viscosity;
            double VisWater = fluid.Water.Viscosity;
            double Bo = fluid.Oil.FVF;
            double Bw = fluid.Water.FVF;
            double Bg = fluid.Gas.FVF;
            CWater = 1 / IPRSetting.ProductivityIndex;
            COil = 1 / IPRSetting.ProductivityIndex;
            Mt = 1 / (fluid.Oil.Viscosity * fluid.Oil.FVF);
            if (IPRSetting.IsRelativePermeability)
            {
                double Soref, Mo_ref, Mw_ref, Mg_ref, Ct, CGas, Mt_new, Mt_ref;
                double Sw, So, Mo_new, Mw_new, Mg_new;
                if (IPRSetting.IsCorrectionForVogel)
                {
                    double Swref = well.CoreyTestProperty.EstimatedWaterSaturationThreePhaseOutput;
                    double Sgref = well.CoreyTestProperty.EstimatedGasSaturationThreePhaseOutput;
                    Soref = 1 - Swref - Sgref;
                    double GORFreeGas = Math.Max(well.CoreyTestProperty.GOR - IPRSetting.GOR, 0);
                    TIPRCalculation.WaterOilSaturationThreePhase(well, well.CoreyTestProperty.WaterCut, GORFreeGas, fluid, out Swref, out Soref);
                    TIPRCalculation.OilWaterGasMobilitythreephase(Swref, Soref, well, fluid, out Mo_ref, out Mw_ref, out Mg_ref);
                    Ct = 1 / IPRSetting.ProductivityIndex;
                    Mt_ref = Mo_ref + Mw_ref;
                    COil = Ct;
                    CWater = Ct;
                    CGas = Ct;
                    //asssume:  referece PI=1/Ct corresponds to reference satrations and reference mobility and estimate saturations at a given WC with simple darcy IPR model
                    TIPRCalculation.WaterOilSaturationThreePhase(well, IPRSetting.WaterCut, 0, fluid, out double Sw0, out double So0);
                    TIPRCalculation.OilWaterGasMobilitythreephase(Sw0, So0, well, fluid, out double Mo, out double Mw, out double Mg);
                    Mt = Mo + Mw;
                    COil = Ct * Mt_ref / Mo;
                    CWater = Ct * Mt_ref / Mw;
                    CGas = Ct * Mt_ref / Mg;
                    Ct = Ct * Mt_ref / Mt;
                    // then we do the same calculations with nearly correct mobilities and correct IPR model
                    TSaturationCalculator3Phase calculator = new TSaturationCalculator3Phase(_iprModel);
                    calculator.WaterOilSaturationThreePhase(Sw0, So0, well, fluid, IPRSetting.WaterCut, 0, 0, reservoir.Pressure, n, COil, Do, CWater, Dw, CGas, Dg, Mo, Mw, Mg, out Sw, out So);
                    TIPRCalculation.OilWaterGasMobilitythreephase(Sw, So, well, fluid, out Mo_new, out Mw_new, out Mg_new);
                    Mt_new = Mo_new + Mw_new;
                    COil = COil * Mo / Mo_new;
                    CWater = CWater * Mw / Mw_new;
                    CGas = CGas * Mg / Mg_new;
                    Ct = Ct * Mt / Mt_new;
                    IPRSetting.ProductivityIndex = 1 / Ct;
                }
                else
                {
                    double Swref = well.CoreyTestProperty.EstimatedWaterSaturationTwoPhaseOutput;
                    // uncomment this line for validation 
                    Swref = TIPRCalculation.WaterSaturation(well, well.CoreyTestProperty.WaterCut, VisOil, VisWater, Bo, Bw);
                    TIPRCalculation.OilWaterMobility(Swref, well, fluid.Oil.Viscosity, VisWater, fluid.Oil.FVF, Bw, out Mo_ref, out Mw_ref);
                    Ct = 1 / IPRSetting.ProductivityIndex;
                    Mt = Mo_ref + Mw_ref;
                    COil = Ct;
                    CWater = Ct;
                    CGas = Ct;

                    TSaturationCalculator2Phase calculator = new TSaturationCalculator2Phase(_iprModel);
                    Sw = calculator.WaterSaturation(well, fluid, IPRSetting.WaterCut,  0, reservoir.Pressure, n, Ct, Do, Ct, Dw, Mt, Mt);
                    TIPRCalculation.OilWaterMobility(Sw, well, fluid.Oil.Viscosity, VisWater, fluid.Oil.FVF, Bw, out Mo_new, out Mw_new);
                    Mt_new = Mo_new + Mw_new;
                    COil = COil * Mt / Mo_new;
                    CWater = CWater * Mt / Mw_new;
                    Ct = Ct * Mt / Mt_new;
                    IPRSetting.ProductivityIndex = 1 / Ct;
                }
                Mt = Mt_new;
            }
            return IPRSetting.ProductivityIndex;
        }
    }
    public class TIPRCalculation
    {
        /// <summary>
        /// calculates IPR table for PI entry IPR model
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="well"></param>
        /// <param name="fluid"></param>
        /// <param name="continueToAOF"></param>
        /// <returns>IPR table for PI entry IPR model</returns>
        public static TIPRBase MainPiEntry(TReservoirProperties reservoir, TWellProperty well, TFluidProperty fluid, TIPRSetting IPRSetting, bool continueToAOF)
        {
            TIPRBase iPRBase = new TIPRBase();
            double qmax;
            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;

            IIPRModel iprModel = new TVogelPientryDarcyIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out double Mt);
            iPRBase.Table = CreateIPRTableVogelPiEntryDarcy(reservoir, fluid, IPRSetting.ProductivityIndex, Fw, continueToAOF, out qmax);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        /// <summary>
        /// Vogel IPR model
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="well"></param>
        /// <param name="fluid"></param>
        /// <param name="continueToAOF"></param>
        /// <returns>IPR table for Vogel IPR model</returns>
        public static TIPRBase MainVogel(TReservoirProperties reservoir, TWellProperty well, TFluidProperty fluid, TIPRSetting IPRSetting, bool continueToAOF)
        {
            TIPRBase iPRBase = new TIPRBase();

            if (IPRSetting.TestBottomHolePressure >= fluid.BubblePressure)
            {
                IPRSetting.ProductivityIndex = IPRSetting.TestRate / (reservoir.Pressure - IPRSetting.TestBottomHolePressure);
            }
            else
            {
                IPRSetting.ProductivityIndex = IPRSetting.TestRate / ((reservoir.Pressure - fluid.BubblePressure) + (fluid.BubblePressure / 1.8) * (1 - 0.2 * (IPRSetting.TestBottomHolePressure / fluid.BubblePressure) - 0.8 * (Math.Pow((IPRSetting.TestBottomHolePressure / fluid.BubblePressure), 2))));
            }

            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;
            double qmax;
            IIPRModel iprModel = new TVogelPientryDarcyIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out double Mt);
            iPRBase.Table = CreateIPRTableVogelPiEntryDarcy(reservoir, fluid, IPRSetting.ProductivityIndex, Fw, continueToAOF, out qmax);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        public static TIPRBase MainDarcy(TReservoirProperties reservoir, TWellProperty well, TFluidProperty fluid, TIPRSetting IPRSetting, double Skin, bool continueToAOF)
        {
            TIPRBase iPRBase = new TIPRBase();
            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;//percent
            double qmax;
            double A_res = reservoir.DrainageArea * 43560;
            double CA = well.DietzShapeFactor;
            double rw = well.Radius;
            double landa = 1.78107;

            Skin = Skin + 0.5 * Math.Log(31.62 / CA);
            double x = 0.5 * Math.Log((4 * A_res) / (landa * CA * rw * rw)) + Skin;
            double Mt = 1 / (fluid.Oil.Viscosity * fluid.Oil.FVF);
            double Permeability = CompactionPermeability(reservoir, IPRSetting.CompactionModelExponent);

            //new formula
            IPRSetting.ProductivityIndex = (1.127 * 0.001 * 2 * Math.PI * Mt * Permeability * reservoir.Thickness) / x;

            IIPRModel iprModel = new TVogelPientryDarcyIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out Mt);
            iPRBase.Table = CreateIPRTableVogelPiEntryDarcy(reservoir, fluid, IPRSetting.ProductivityIndex, Fw, continueToAOF, out qmax);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        public static TIPRBase MainFetkovich(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, TIPRSetting IPRSetting, double Skin, bool continueToAOF)
        {
            TIPRBase iPRBase = new TIPRBase();
            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;
            double qmax;

            double A_res = reservoir.DrainageArea * 43560;
            double CA = well.DietzShapeFactor;
            double rw = well.Radius;
            double landa = 1.78107;

            Skin = Skin + 0.5 * Math.Log(31.62 / CA);
            double x = 0.5 * Math.Log((4 * A_res) / (landa * CA * rw * rw)) + Skin;
            double Mt = 1 / (fluid.Oil.Viscosity * fluid.Oil.FVF);
            double Permeability = CompactionPermeability(reservoir, IPRSetting.CompactionModelExponent);

            IPRSetting.ProductivityIndex = (1.127 * 0.001 * 2 * Math.PI * Mt * Permeability * reservoir.Thickness) / x;

            IIPRModel iprModel = new TVogelPientryDarcyIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out Mt);
            iPRBase.Table = CreatIPRTableFetkovich(reservoir, fluid, well, Fw, IPRSetting.RelativePermeabilityOfOil, IPRSetting.ProductivityIndex, continueToAOF, out qmax);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        /// <summary>
        /// Jones model: PrOpt-Pwf=Cq+Dq^2
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="fluid"></param>
        /// <param name="well"></param>
        /// <param name="IPRSetting"></param>
        /// <param name="Skin"></param>
        /// <param name="continueToAOF"></param>
        /// <returns>IPR Data flowrate(STBD) vs pressure (psi) and productivity index</returns>
        public static TIPRBase MainJonesLiquid(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, TIPRSetting IPRSetting, double Skin, bool continueToAOF)
        {
            TIPRBase iPRBase = new TIPRBase();
            TIPRTable tableRow = new TIPRTable();

            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;
            double qmax;

            double beta = TBeta.Samsuri(reservoir.Permeability); //beta unit (1/ft), permeability unit (mD)

            double A_res = reservoir.DrainageArea * 43560; //ft2
            double rw = well.Radius; //ft
            double hp = well.PerforationProperty.Interval; //ft
            double CA = well.DietzShapeFactor;
            double re = Math.Sqrt(A_res / Math.PI); //ft

            double landa = 1.78107;
            Skin = Skin + 0.5 * Math.Log(31.62 / CA);
            double x = 0.5 * Math.Log((4 * A_res) / (landa * CA * rw * rw)) + Skin; //PSS IPR
            double Permeability = CompactionPermeability(reservoir, IPRSetting.CompactionModelExponent); // mD

            double Moi = 1 / (fluid.Oil.Viscosity * fluid.Oil.FVF);
            double Mwi = 1 / (fluid.Water.Viscosity * fluid.Water.FVF);
            double Mgi = 1 / (fluid.Gas.Viscosity * fluid.Gas.FVF);
            JonesLiquidParameters(Moi, reservoir.Pressure, fluid.Oil.FVF, fluid.Oil.Density, Permeability, hp, x, rw, re, beta, out double COil, out double DOil);
            JonesLiquidParameters(Mwi, reservoir.Pressure, fluid.Water.FVF, fluid.Water.Density, Permeability, hp, x, rw, re, beta, out double CWater, out double DWater);
            JonesLiquidParameters(Mgi, reservoir.Pressure, fluid.Gas.FVF, fluid.Gas.Density, Permeability, hp, x, rw, re, beta, out double CGas, out double DGas);

            IPRSetting.ProductivityIndex = 1 / COil;

            IIPRModel iprModel = new TJonesIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out COil, out CWater, out double Mt, DOil, DWater, DGas);

            if (IPRSetting.IsRelativePermeability)
            {
                List<double> PList = new List<double>();
                PList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure - 0.1, 0);
                foreach (var p in PList)
                {
                    double qo = 0;
                    double qw = 0;
                    double qt = 0;
                    if (p < reservoir.Pressure)
                    {
                        qo = iprModel.LiquidRate(COil, 0, DOil, p, reservoir.Pressure);
                        qw = iprModel.LiquidRate(CWater, 0, DWater, p, reservoir.Pressure);
                        Fw = qw / (qo + qw); //for  check 
                        qt = iprModel.LiquidRate( 1/IPRSetting.ProductivityIndex, 0, DOil, p, reservoir.Pressure);
                        qo = qt * (1 - Fw);
                    }
                    qt = (qo + qw);
                    tableRow = new TIPRTable
                    {
                        LiquidRate = qt,
                        OilRate = qo,
                        IPRPressure = p
                    };
                    iPRBase.Table.Add(tableRow);
                };
                qmax = tableRow.LiquidRate;
            }
            else
            {
                iPRBase.Table = CreatIPRTableJonesLiquid(reservoir, COil, DOil, Fw, continueToAOF, out qmax);
            }
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }
       
        /// <summary>
        /// Jones model: PrOpt-Pwf=Cq+Dq^2
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="fluid"></param>
        /// <param name="well"></param>
        /// <param name="IPRSetting"></param>
        /// <param name="continueToAOF"></param>
        /// <returns></returns>
        public static TIPRBase MainJonesMultiRateLiquid(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, TIPRSetting IPRSetting, bool continueToAOF)
        {
            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;
            double qmax;

            TIPRBase iPRBase = new TIPRBase();
            List<double> Pwf = new List<double>();
            List<double> Q = new List<double>();   //x
            List<double> dp_Q = new List<double>(); //y
            bool EstimateReservoirPressure = false;
            for (int i = 0; i < well.MultiRateData.Count; i++)
            {
                if (!(well.MultiRateData[i].LiquidRate == 0 ))
                {
                    Pwf.Add(well.MultiRateData[i].Pressure);
                    Q.Add(well.MultiRateData[i].LiquidRate);
                    dp_Q.Add((reservoir.Pressure - Pwf.Last()) / Q.Last());
                    if (reservoir.Pressure < Pwf.Last())
                    {
                        EstimateReservoirPressure = true;
                    }
                }
            }
            double C, D, Rsquared;
            if (EstimateReservoirPressure)
            {
                QuadraticRegression(Q, Pwf, out D, out C, out reservoir.Pressure, out Rsquared);                
                D = -1 * D;
                C = -1 * C;
            }
            else
            {
                LinearRegression(Q, dp_Q, out C, out D, out Rsquared);
            }
            double Dg = D * (fluid.Gas.FVF * fluid.Gas.FVF * fluid.Gas.Density) / (fluid.Oil.FVF * fluid.Oil.FVF * fluid.Oil.Density);
            double Dw = D * (fluid.Water.FVF * fluid.Water.FVF * fluid.Water.Density) / (fluid.Oil.FVF * fluid.Oil.FVF * fluid.Oil.Density);
            IPRSetting.ProductivityIndex = 1 / C;
            IIPRModel iprModel = new TJonesIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out double Mt, D, D, Dg);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            C = 1 / IPRSetting.ProductivityIndex;
            iPRBase.Table = CreatIPRTableJonesLiquid(reservoir, C, D, Fw, continueToAOF, out qmax);
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        /// <summary>
        /// MultiRate Fetkovich: C((PrOpt^2 - Pwf^2) / 1000)^n
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="fluid"></param>
        /// <param name="well"></param>
        /// <param name="IPRSetting"></param>
        /// <param name="continueToAOF"></param>
        /// <returns>IPR table +  C, n and AOF</returns>
        public static TIPRBase MainFetkovichMultiRateLiquid(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, TIPRSetting IPRSetting, bool continueToAOF)
        {            
            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;
            double qmax;

            TIPRBase iPRBase = new TIPRBase();
            List<double> Pwf = new List<double>();
            List<double> q = new List<double>();
            List<double> WeightFactor = new List<double>();
            List<double> x = new List<double>(); //x
            List<double> y = new List<double>(); //y
            double xi, yi;
            bool EstimateReservoirPressure = false;
            // for injection wells
            for (int i = 0; i < well.MultiRateData.Count; i++)
            {
                if (reservoir.Pressure < well.MultiRateData[i].Pressure)
                {
                    EstimateReservoirPressure = true;
                    reservoir.Pressure = well.MultiRateData[i].Pressure + 0.1;
                }
            }
            for (int i = 0; i < well.MultiRateData.Count; i++)
            {
                if (!(well.MultiRateData[i].LiquidRate == 0))
                {
                    xi = Math.Log10(Math.Abs(reservoir.Pressure * reservoir.Pressure - well.MultiRateData[i].Pressure * well.MultiRateData[i].Pressure + 0.000001) / 1000);
                    yi = Math.Log10(well.MultiRateData[i].LiquidRate);
                    x.Add(xi);
                    y.Add(yi);
                    if (well.MultiRateData[i].Pressure <= fluid.BubblePressure)
                    {
                        WeightFactor.Add(1);
                    }
                    else if (Math.Abs(reservoir.Pressure - well.MultiRateData[i].Pressure) < 20)
                    {
                        WeightFactor.Add(0.01);
                    }
                    else
                    {
                        WeightFactor.Add(0.7);
                    }
                    Pwf.Add(well.MultiRateData[i].Pressure);
                    q.Add(well.MultiRateData[i].LiquidRate);
                }
            }
            double logC, C, n, Rsquared;
            NMOptimizer.TObjectiveFunctionDelegate objectiveFunction3Param = parameters =>
            {
                double COpt = parameters[0];
                double PrOpt = parameters[1];
                double nOpt = parameters[2];
                double errorSum = 0.0;
                for (int i = 0; i < q.ToArray().Length; i++)
                {
                    // Calculate predicted q using your model
                    double modelValue = COpt * Math.Pow((PrOpt * PrOpt - Pwf.ToArray()[i] * Pwf.ToArray()[i]) / 1000.0, nOpt);

                    // Calculate squared error
                    double error = q.ToArray()[i] - modelValue;
                    errorSum += error * error;
                }
                return errorSum; // Objective: minimize sum of squared errors
            };
            NMOptimizer.TObjectiveFunctionDelegate objectiveFunction2Param = parameters =>
            {
                double COpt = parameters[0];
                double nOpt = parameters[1];
                double errorSum = 0.0;
                for (int i = 0; i < q.ToArray().Length; i++)
                {
                    // Calculate predicted q using your model
                    double modelValue = COpt * Math.Pow((reservoir.Pressure * reservoir.Pressure - Pwf.ToArray()[i] * Pwf.ToArray()[i]) / 1000.0, nOpt);

                    // Calculate squared error
                    double error = q.ToArray()[i] - modelValue;
                    errorSum += error * error;
                }
                return errorSum; // Objective: minimize sum of squared errors
            };

            if (EstimateReservoirPressure)
            {
                // Nonlinear regression with 3 parameters (C,Pres, n)
                LinearRegression(x, y, out logC, out n, out Rsquared);
                C = Math.Pow(10, logC);
                double Cmax = 3 * C;
                double Pmax = 3 * reservoir.Pressure;
                double nmax = 2 * n;
                double nmin = 0.25 * n;
                double error, CNew, PrNew, nNew;
                error = 1;
                if (C < 0.1) 
                {
                     Cmax = 1;
                }
                if (n < 0.5)
                {
                    nmax = 2.5;
                }

                while (error > 0.00001)
                {
                    // initial guesses and bounds for parameters
                    double[] initialValues = new double[] { C, reservoir.Pressure, n };  // C, PrOpt, n
                    double[] lowerBound = new double[] { 0, reservoir.Pressure, nmin };  //  lower bounds
                    double[] upperBound = new double[] { Cmax, Pmax, nmax};   //  upper bounds

                    TNelderMeadOptimization optimizer;

                    double[] optimalParameters = TOptimizer.CurveFitting(
                    numberOfVariable: 3,
                    objectiveFunction: objectiveFunction3Param,
                    initialValues: initialValues,
                    upperBound: upperBound,
                    lowerBound: lowerBound,
                    out optimizer,
                    acceptableMinimum: 1E-12,
                    errorTolerance: 0.00001,
                    maxFunctionCall: 90000,
                    isSingle: false,
                    numberOfInitialSearchTrial: 40000,
                    complexCount: 6
                );

                    CNew = optimalParameters[0];
                    PrNew = optimalParameters[1];
                    nNew = optimalParameters[2];
                    error = (C - CNew) * (C - CNew) + (reservoir.Pressure - PrNew) * (reservoir.Pressure - PrNew) + (n - nNew) * (n - nNew);
                    Pmax = PrNew + Math.Abs(reservoir.Pressure - PrNew);
                    nmax = nNew + 0.5 * Math.Abs(n - nNew);
                    nmin = nNew - 0.5 * Math.Abs(n - nNew);
                    Cmax = CNew + Math.Abs(C - CNew);
                    C = CNew;
                    reservoir.Pressure = PrNew;
                    n = nNew;
                }
            }
            else
            {
                // Nonlinear regression with 2 params (C, n), reservoir pressure fixed
                LinearRegression(x, y, out logC, out n, out Rsquared);
                C = Math.Pow(10, logC);
                double Cmax = 3 * C;
                double nmax = 2 * n;
                double nmin = 0.25 * n;
                if (C < 0.1)
                {
                    Cmax = 1;
                }
                if (n < 0.5)
                {
                    nmax = 2;
                }

                // initial guesses and bounds for parameters
                double[] initialValues = new double[] { C, n };  // C, n
                double[] lowerBound = new double[] { 0, nmin };        // lower bounds
                double[] upperBound = new double[] {Cmax, nmax };   // upper bounds

                TNelderMeadOptimization optimizer;

                double[] optimalParameters = TOptimizer.CurveFitting(
                numberOfVariable: 2,
                objectiveFunction: objectiveFunction2Param,
                initialValues: initialValues,
                upperBound: upperBound,
                lowerBound: lowerBound,
                out optimizer,
                acceptableMinimum: 1E-12,
                errorTolerance: 0.00001,
                maxFunctionCall: 90000,
                isSingle: false,
                numberOfInitialSearchTrial: 40000,
                complexCount: 6
            );

                C = optimalParameters[0];
                n = optimalParameters[1];
            }

            IPRSetting.ProductivityIndex = C;
            IIPRModel iprModel = new TMultiRateFetkovichIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out double Mt, 0, 0, 0, n);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            C = IPRSetting.ProductivityIndex;
            iPRBase.Table = CreatIPRTableMultiRateFetkovich(reservoir, C, n, Fw, continueToAOF);
            return iPRBase;
        }

        public static TIPRBase MainTransientIPR(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, TIPRSetting IPRSetting, double Skin, bool continueToAOF)
        {
            reservoir.Compresibility = 8.5707e-06;
            TIPRBase iPRBase = new TIPRBase();
            double Fw = IPRSetting.WaterCut;
            IPRSetting.WaterCut = IPRSetting.WaterCut * 100;
            double qmax;
            double A_res = reservoir.DrainageArea * 43560;
            double CA = well.DietzShapeFactor;
            double rw = well.Radius;
            double re = Math.Sqrt(A_res / Math.PI);
            // Convert input time from day to hr
            double time = well.TransientTime * 24;
            Skin += 0.5 * Math.Log(31.62 / CA);
            double Mt = 1 / (fluid.Oil.Viscosity * fluid.Oil.FVF);
            double Permeability = CompactionPermeability(reservoir, IPRSetting.CompactionModelExponent);
            double TPSS = reservoir.Porosity * fluid.Oil.Viscosity * reservoir.Compresibility * A_res * 0.1 / (0.0002637 * Permeability); // TDA=0.1 start of pss 

            if (time < TPSS)
            {
                double f_t = Math.Log10(Permeability * time / (reservoir.Porosity * fluid.Oil.Viscosity * reservoir.Compresibility * rw * rw)) - 3.23 + 0.87 * Skin;
                IPRSetting.ProductivityIndex = Mt * Permeability * reservoir.Thickness / (162.6 * f_t);
            }
            else 
            {
                double f_t = Math.Log10(Permeability * TPSS / (reservoir.Porosity * fluid.Oil.Viscosity * reservoir.Compresibility * rw * rw)) - 3.23 + 0.87 * Skin;
                IPRSetting.ProductivityIndex = Mt * Permeability * reservoir.Thickness / (162.6 * f_t);
            }
            IIPRModel iprModel = new TVogelPientryDarcyIPRModel();
            TRelativePermeabilityCorrection relativePermeabilityCorrection = new TRelativePermeabilityCorrection(iprModel);
            IPRSetting.ProductivityIndex = relativePermeabilityCorrection.RelativePermeabilityCorrection(well, reservoir, fluid, IPRSetting, out double COil, out double CWater, out Mt);
            iPRBase.Table = CreateIPRTableVogelPiEntryDarcy(reservoir, fluid, IPRSetting.ProductivityIndex, Fw, continueToAOF, out qmax);
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        /// <summary>
        /// calculates IPR table for Jones Gas IPR model
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="fluid"></param>
        /// <param name="well"></param>
        /// <param name="WaterCut"></param>
        /// <param name="Skin"></param>
        /// <param name="N"></param>
        /// <param name="SPG"></param>
        /// <param name="Zfactor"></param>
        /// <param name="visWater"></param>
        /// <param name="visGas"></param>
        /// <param name="FVFwater"></param>
        /// <param name="FVFgas"></param>
        /// <returns>IPR table for Jones Gas IPR model , qg (MMscfD)</returns>        
        public static TIPRBase MainJonesGas(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, TIPRSetting IPRSetting, double Skin,  double SPG, double Zfactor, bool continueToAOF)
        {
            TIPRTable tableRow = new TIPRTable();
            TIPRBase iPRBase = new TIPRBase();

            double A_res = reservoir.DrainageArea * 43560;
            double rw = well.Radius;
            double hp = well.PerforationProperty.Interval; // or length???
            double CA = well.DietzShapeFactor;
            double re = Math.Sqrt(A_res / Math.PI);

            double landa = 1.78107;
            Skin = Skin + 0.5 * Math.Log(31.6 / CA);
            double x = 0.5 * Math.Log((4 * A_res) / (landa * CA * rw * rw)) + Skin;

            double Keffo = CompactionPermeability(reservoir, IPRSetting.CompactionModelExponent);

            double beta = TBeta.Samsuri(reservoir.Permeability); // 1/ft
            double C = 1.424 * Zfactor * (reservoir.Temperature + 459.67) * fluid.Oil.Viscosity * x / (Keffo * hp);
            iPRBase.ProductivityIndex = 1 / C;

            double D = 3.16 * 1e-18 * beta * SPG * Zfactor * (reservoir.Temperature + 459.67) * (1 / rw - 1 / re) / (hp * hp);
            double qmx = QmaxJones("gas", C, D, reservoir.Pressure);

            List<double> qList = new List<double>();
            qList = TMathOperations.GenerateLineaeSpace(20, 0, qmx);

            foreach (var q in qList)
            {
                double Pwf = Math.Sqrt(Math.Abs(reservoir.Pressure * reservoir.Pressure - q * (C + D * q)));
                tableRow = new TIPRTable
                {
                    LiquidRate = q / 1000000, // this is gas rate MMSTFD
                    OilRate = q * (1 - IPRSetting.WaterCut) / 1000000, // ???
                    IPRPressure = Pwf
                };
                iPRBase.Table.Add(tableRow);
            }
            return iPRBase;
        }

        /// <summary>
        /// gas flow rate table for 
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="fluid"></param>
        /// <param name="well"></param>
        /// <param name="waterCut"></param>
        /// <param name="Skin"></param>
        /// <returns></returns>
        public static TIPRBase MainJonesMultiRateGas(TReservoirProperties reservoir, TWellProperty well, double waterCut)
        {
            TIPRBase iprbase = new TIPRBase();
            TIPRTable tableRow = new TIPRTable();
            double Pws2 = reservoir.Pressure * reservoir.Pressure;
            List<double> Pwf2 = new List<double>();
            List<double> Q = new List<double>(); //x
            List<double> dp2_Q = new List<double>();//y
            bool EstimateReservoirPressure = false;
            for (int i = 0; i < well.MultiRateData.Count; i++)
            {
                if (!(well.MultiRateData[i].LiquidRate == 0))
                {
                    Pwf2.Add(well.MultiRateData[i].Pressure * well.MultiRateData[i].Pressure);
                    Q.Add(well.MultiRateData[i].LiquidRate);
                    dp2_Q.Add((Pws2 - Pwf2.Last()) / Q.Last());
                    if (Pws2 < Pwf2.Last())
                    {
                        EstimateReservoirPressure = true;
                    }
                }
            }
            double C, D, Rsquared, Pws;
            if (EstimateReservoirPressure)
            {
                QuadraticRegression(Q, Pwf2, out D, out C, out Pws2, out Rsquared);
                D = -1 * D;
                C = -1 * C;
                Pws = Math.Sqrt(Pws2);
            }
            else
            {
                LinearRegression(Q, dp2_Q, out C, out D, out Rsquared);
                Pws = reservoir.Pressure;
            }
            double Qmax = QmaxJones("gas", C, D, Pws);
            double oilCut = 1 - waterCut;
            iprbase.ProductivityIndex = 1 / C;
            List<double> qList = new List<double>();
            qList = TMathOperations.GenerateLineaeSpace(20, 0, Qmax);
            foreach (var q in qList)
            {
                double PWellFlowing = Pws - q * (C + D * q);
                tableRow = new TIPRTable
                {
                    LiquidRate = q, // this ia gas rate
                    OilRate = q, //?? 
                    IPRPressure = PWellFlowing
                };
                iprbase.Table.Add(tableRow);
            }

            return iprbase;
        }


        /// <summary>
        /// Gas IPR MODEL: Forchiemer
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="well"></param>
        /// <param name="IPRSetting"></param>
        /// <param name="a">non-darcy flow coefficient</param>
        /// <param name="b">darcy flow coefficient</param>
        /// <returns></returns>
        public static TIPRBase MainForchiemer(TReservoirProperties reservoir, TWellProperty well, TIPRSetting IPRSetting,double a, double b, bool continueToAOF) 
        {
            TIPRTable tableRow = new TIPRTable();
            TIPRBase iPRBase = new TIPRBase();

            double qmax = FlowRateForchiemerGas(0, reservoir.Pressure, a, b);
            List<double> pList = GeneratePressureList(0, reservoir.Pressure);

            List<TIPRTable> table = new List<TIPRTable>();
            foreach (var p in pList)
            {
                double q = FlowRateForchiemerGas(p, reservoir.Pressure, a, b);
                tableRow = new TIPRTable
                {
                    LiquidRate = q,
                    OilRate = q * (1 - IPRSetting.WaterCut),
                    IPRPressure = p
                };
                table.Add(tableRow);
            }
            iPRBase.Table = table;
            iPRBase.ProductivityIndex = IPRSetting.ProductivityIndex;
            iPRBase.AOF = qmax;
            return iPRBase;
        }

        private static double FlowRateForchiemerGas(double Pwf, double ReservoirPressure, double a, double b)
        {
            double q = (-b + Math.Sqrt(b * b + 4 * a * (ReservoirPressure * ReservoirPressure - Pwf * Pwf))) / (2 * a);
            return q;
        }

        /// <summary>
        /// calculates total flow rate at each bottom-hole pressure
        /// </summary>
        /// <param name="Pwf">psi</param>
        /// <param name="ProductivityIndex">STBD/psi</param>
        /// <param name="ReservoirPressure">psi</param>
        /// <param name="BubblePressure">oil bubble pressure, psi</param>
        /// <param name="Fw">waterfractional flow (qw/(qo+qw))</param>
        /// <returns>total water and oil flowrate</returns>
        private static double FlowrateVogelPiEntryDarcy(double Pwf, double ProductivityIndex, double ReservoirPressure, double BubblePressure, double Fw)
        {
            double qBubble = ProductivityIndex * (ReservoirPressure - BubblePressure);
            double qMax = qBubble + (ProductivityIndex * BubblePressure / 1.8);
            double Pwfg = Fw * (ReservoirPressure - (qMax / ProductivityIndex));
            double oilCut = 1 - Fw;
            double q, a, b, c, d, cd, cg, tanB;

            if (Pwf >= BubblePressure)
            {
                q = ProductivityIndex * (ReservoirPressure - Pwf);
            }
            else if (Pwf > Pwfg && BubblePressure > Pwf)
            {

                a = (Pwf + 0.125 * (1 - Fw) * BubblePressure - Fw * ReservoirPressure) / (0.125 * (1 - Fw) * BubblePressure);
                b = Fw / (0.125 * (1 - Fw) * BubblePressure * ProductivityIndex);
                c = (2 * a * b) + 80 / (qMax - qBubble);
                d = a * a - 80 * qBubble / (qMax - qBubble) - 81;

                if (b == 0)//////////////b==0
                {
                    q = Math.Abs(d / c);
                }
                else
                {
                    q = (-c + Math.Sqrt(c * c - 4 * b * b * d)) / (2 * b * b);
                }
            }
            else
            {
                cd = Fw * (0.001 * qMax / ProductivityIndex) + (1 - Fw) * 0.125 * BubblePressure * (-1 + Math.Sqrt(81 - 80 * ((0.999 * qMax - qBubble) / (qMax - qBubble))));
                cg = 0.001 * qMax;
                tanB = cd / cg;
                q = (Pwfg + qMax * tanB - Pwf) / tanB;
            }
            return q;
        }

        public static List<TIPRTable> CreateIPRTableVogelPiEntryDarcy(TReservoirProperties reservoir, TFluidProperty fluid, double pi, double Fw, bool continueToAOF, out double qmax)
        {
            qmax = FlowrateVogelPiEntryDarcy(0, pi, reservoir.Pressure, fluid.BubblePressure, Fw);
            List<double> pList = GeneratePressureList(fluid.BubblePressure, reservoir.Pressure);

            resetPressureList:
            TIPRTable tableRow;
            List<TIPRTable> table = new List<TIPRTable>();
            foreach (var p in pList)
            {
                double q = FlowrateVogelPiEntryDarcy(p, pi, reservoir.Pressure, fluid.BubblePressure, Fw);
                tableRow = new TIPRTable
                {
                    LiquidRate = q,
                    OilRate = q * (1 - Fw),
                    IPRPressure = p
                };
                table.Add(tableRow);
                if (!continueToAOF)
                {
                    if (q > TModelSetting.IPRLiquidUpperLimit)
                    {
                        // In some cases liquid rate exceed limit but because of calculation above bubble pressure, just 2 point is add so the list is regenerated with more point from reservoir pressure to this point
                        if (table.Count < 7)
                        {
                            pList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure, p);
                            goto resetPressureList;
                        }
                        break;
                    }
                }
            }
            return table;
        }
        
        public static List<TIPRTable> CreatIPRTableFetkovich(TReservoirProperties reservoir, TFluidProperty fluid, TWellProperty well, double Fw, double Kro, double pi, bool continueToAOF, out double qmax)
        {
            qmax = 0;

            List<double> pList = GeneratePressureList(fluid.BubblePressure, reservoir.Pressure);
            
            resetPressureList:
            
            List<TIPRTable> table = new List<TIPRTable>();

            TIPRTable tableRow = new TIPRTable();

            double q, a, b, c, d, cd, cg, tanB;

            if (Fw >= 0.99)
            {
                double qBubble = pi * (reservoir.Pressure - fluid.BubblePressure);
                double qmx = qBubble + pi * fluid.BubblePressure / 1.8;
                double Pwfg = Fw * (reservoir.Pressure - (qmx / pi));
                foreach (var p in pList)
                {
                    if (p >= fluid.BubblePressure)
                    {
                        q = pi * (reservoir.Pressure - p);
                    }
                    else if (fluid.BubblePressure > p && p > Pwfg)
                    {
                        qBubble = pi * (reservoir.Pressure - fluid.BubblePressure);
                        qmx = qBubble + pi * fluid.BubblePressure / 1.8;
                        a = (p + 0.125 * (1 - Fw) * fluid.BubblePressure - Fw * reservoir.Pressure) / (0.125 * (1 - Fw) * fluid.BubblePressure);
                        b = Fw / (0.125 * (1 - Fw) * fluid.BubblePressure * pi);
                        c = (2 * a * b) + 80 / (qmx - qBubble);
                        d = a * a - 80 * qBubble / (qmx - qBubble) - 81;
                        if (b == 0)
                        {
                            q = Math.Abs(d / c);
                        }
                        else
                        {
                            q = (-c + Math.Sqrt(c * c - 4 * b * b * d)) / (2 * b * b);
                        }
                    }
                    else
                    {
                        cd = Fw * (0.001 * qmx / pi) + (1 - Fw) * 0.125 * fluid.BubblePressure * (-1 + Math.Sqrt(81 - 80 * ((0.999 * qmx - qBubble) / (qmx - qBubble))));
                        cg = 0.001 * qmx;
                        tanB = cd / cg;
                        q = (Pwfg + qmx * tanB - p) / tanB;
                    }

                    tableRow = new TIPRTable
                    {
                        LiquidRate = q,
                        OilRate = q * (1 - Fw),
                        IPRPressure = p
                    };
                    qmax = q;
                    table.Add(tableRow);
                    if (!continueToAOF)
                    {
                        if (q > TModelSetting.IPRLiquidUpperLimit)
                        {
                            // In some cases liquid rate exceed limit but because of calculation above bubble pressure, just 2 point is add so the list is regenerated with more point from reservoir pressure to this point
                            if (table.Count < 7)
                            {
                                pList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure, p);
                                goto resetPressureList;
                            }
                            break;
                        }
                    }
                }
            }
            else
            {
                if (reservoir.Pressure >= fluid.BubblePressure)
                {
                    double jprin;
                    foreach (var p in pList)
                    {
                        if (p >= fluid.BubblePressure)
                        {
                            q = pi * (reservoir.Pressure - p);
                        }
                        else
                        {
                            jprin = (1 / reservoir.Pressure) * (Kro / 2) * pi;
                            q = pi * Math.Abs(reservoir.Pressure - fluid.BubblePressure) + jprin * (fluid.BubblePressure * fluid.BubblePressure - p * p);
                        }

                        tableRow = new TIPRTable
                        {
                            LiquidRate = q,
                            OilRate = q * (1 - Fw),
                            IPRPressure = p
                        };
                        qmax = q;
                        table.Add(tableRow);
                        if (!continueToAOF)
                        {
                            if (q > TModelSetting.IPRLiquidUpperLimit)
                            {
                                // In some cases liquid rate exceed limit but because of calculation above bubble pressure, just 2 point is add so the list is regenerated with more point from reservoir pressure to this point
                                if (table.Count < 7)
                                {
                                    pList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure, p);
                                    goto resetPressureList;
                                }
                                break;
                            }
                        }
                    }
                }
                else
                {
                    foreach (var p in pList)
                    {
                        if (p >= fluid.BubblePressure)
                        {
                            q = pi * (reservoir.Pressure - p);
                        }
                        else
                        {
                            double jprin = (1 / reservoir.Pressure) * (Kro / 2) * pi;
                            q = jprin * (reservoir.Pressure * reservoir.Pressure - p * p);
                        }

                        tableRow = new TIPRTable
                        {
                            LiquidRate = q,
                            OilRate = q * (1 - Fw),
                            IPRPressure = p
                        };
                        qmax = q;
                        table.Add(tableRow);
                        if (!continueToAOF)
                        {
                            if (q > TModelSetting.IPRLiquidUpperLimit)
                            {
                                // In some cases liquid rate exceed limit but because of calculation above bubble pressure, just 2 point is add so the list is regenerated with more point from reservoir pressure to this point
                                if (table.Count < 7)
                                {
                                    pList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure, p);
                                    goto resetPressureList;
                                }
                                break;
                            }
                        }
                    }
                }
            }
            return table;
        }
        
        public static List<TIPRTable> CreatIPRTableMultiRateFetkovich(TReservoirProperties reservoir, double C, double n, double Fw, bool continueToAOF)
        {
            IIPRModel iprModel = new TMultiRateFetkovichIPRModel();
            TIPRTable tableRow = new TIPRTable();
            List<TIPRTable> table = new List<TIPRTable>();
            List<double> PList = new List<double>();
            PList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure - 0.1, 0);

            double qt;
            foreach (var p in PList)
            {
                qt = iprModel.LiquidRate(C, n, 0,p, reservoir.Pressure);
                tableRow = new TIPRTable
                {
                    LiquidRate = qt,
                    OilRate = qt * (1 - Fw),
                    IPRPressure = p
                };
                table.Add(tableRow);
                if (!continueToAOF)
                {
                    if (qt > TModelSetting.IPRLiquidUpperLimit)
                    {
                        break;
                    }
                }
            }
            return table;
        }
        
        public static List<TIPRTable> CreatIPRTableJonesLiquid(TReservoirProperties reservoir, double Ct, double Dt, double Fw, bool continueToAOF, out double qmax)
        {
            IIPRModel iprModel = new TJonesIPRModel();
            TIPRTable tableRow = new TIPRTable();
            List<TIPRTable> table = new List<TIPRTable>();
            List<double> PList = new List<double>();
            PList = TMathOperations.GenerateLineaeSpace(20, reservoir.Pressure - 0.1, 0);

            qmax = QmaxJones("liquid", Ct, Dt, reservoir.Pressure);
            double qt;
            foreach (var p in PList)
            {
                qt = iprModel.LiquidRate(Ct, 0, Dt, p, reservoir.Pressure);
                tableRow = new TIPRTable
                {
                    LiquidRate = qt,
                    OilRate = qt * (1 - Fw),
                    IPRPressure = p
                };
                table.Add(tableRow);
                if (!continueToAOF)
                {
                    if (qt > TModelSetting.IPRLiquidUpperLimit)
                    {
                        break;
                    }
                }
            }
            return table;
        }

        /// <summary>
        /// estimate Jones liquid parameters (Pres-Pwf=Cq+Dq^2)
        /// </summary>
        /// <param name="M">mobility Kr/(vis*FVF), 1/cp</param>
        /// <param name="ReservoirPressure">averaage reservoir pressure, psi</param>
        /// <param name="FVF">formation volume factor</param>
        /// <param name="density">density, pcf</param>
        /// <param name="Permeability">reservoir permeability (md)</param>
        /// <param name="hp">perforation interval, ft</param>
        /// <param name="x">a parameter representive of ln(re/rw)....</param>
        /// <param name="rw">wellbore radius, ft</param>
        /// <param name="re">reservoir drainage radius, ft</param>
        /// <param name="beta">turbulancy coefficient, 1/ft</param>
        /// <param name="C"></param>
        /// <param name="D"></param>
        public static void JonesLiquidParameters(double M, double ReservoirPressure, double FVF, double density, double Permeability, double hp, double x, double rw, double re, double beta, out double C, out double D)
        {
            C = 1 / (1.127 * 0.001 * 2 * Math.PI * M * Permeability * hp) * x;
            D = 9.08 * 1e-13 * beta * FVF * FVF * density / (4 * Math.PI * Math.PI * hp * hp) * (1 / rw - 1 / re);
        }

        public static void OilWaterMobility(double Sw, TWellProperty well, double visOil, double visWater, double FVFOil, double FVFWater, out double Mo, out double Mw)
        {
            double Kro = OilRelPerm(well.OilRelativeProperty, well.WaterRelativeProperty, Sw);
            double Krw = WaterRelPerm(well.OilRelativeProperty, well.WaterRelativeProperty, Sw);
            Mo = Kro / (FVFOil * visOil);
            Mw = Krw / (visWater * FVFWater);
        }

        public static double CalculateDietzShapeFactor(double Length, double Width, double DistanceToSide, double DistanceToEdge)
        {
            return Length + Width + DistanceToSide + DistanceToEdge;
        }

        public static List<double> CalculateAPIRP(double APIRP431, double APIRP432, double GunDiameter, double ShotPhasing, double WellboreRadius, double ExternalCasingDiameter, double CasingWeight, double CasingElasticLimit, double RockDensity, double ReservoirStress, double ReservoirUniaxialCompressiveStrength)
        {
            List<double> list = new List<double>();

            list.Add(APIRP431 + APIRP432 + GunDiameter + ShotPhasing + WellboreRadius + ExternalCasingDiameter + CasingWeight + CasingElasticLimit + RockDensity + ReservoirStress + ReservoirUniaxialCompressiveStrength);
            list.Add(APIRP431 + APIRP432 + GunDiameter + ShotPhasing + WellboreRadius + ExternalCasingDiameter + CasingWeight + CasingElasticLimit + RockDensity + ReservoirStress + ReservoirUniaxialCompressiveStrength);
            list.Add(APIRP431 + APIRP432 + GunDiameter + ShotPhasing + WellboreRadius + ExternalCasingDiameter + CasingWeight + CasingElasticLimit + RockDensity + ReservoirStress + ReservoirUniaxialCompressiveStrength);

            return list;
        }

        /// <summary>
        /// line: y=bx+a
        /// </summary>
        /// <param name="x"></param>
        /// <param name="y"></param>
        /// <param name="a"></param>
        /// <param name="b"></param>
        /// <param name="Rsquared"></param>
        public static void LinearRegression(List<double> x, List<double> y, out double a, out double b, out double Rsquared)
        {
            double sumx = x.Sum();
            double averagex = ((double)sumx) / x.Count;
            double sumy = y.Sum();
            double averagey = ((double)sumy) / y.Count;
            double sum1 = 0;
            double sum2 = 0;
            double SSE = 0;
            double SST = 0;
            for (int i = 0; i < x.Count; i++)
            {
                sum1 += (x[i] - averagex) * (y[i] - averagey);
                sum2 += (x[i] - averagex) * (x[i] - averagex);
            }
            b = sum1 / sum2;
            a = averagey - b * averagex;
            for (int i = 0; i < x.Count; i++)
            {
                SSE += Math.Pow((y[i] - b - a * x[i]), 2);
                SST += (y[i] - averagey) * (y[i] - averagey);
            }
            Rsquared = 1 - SSE / SST;
        }

        /// <summary>
        /// y=ax^2+bx+c
        /// </summary>
        /// <param name="x"></param>
        /// <param name="y"></param>
        /// <param name="a"></param>
        /// <param name="b"></param>
        /// <param name="c"></param>
        public static void QuadraticRegression(List<double> x, List<double> y, out double a, out double b, out double c, out double Rsquared)
        {
            double n = x.Count;
            double sumx = x.Sum();
            double averagex = ((double)sumx) / n;

            double sumy = y.Sum();
            double averagey = ((double)sumy) / n;

            double averagex2 = 0;
            for (int i = 0; i < x.Count; i++)
            {
                averagex2 += (x[i] * x[i]);
            }
            averagex2 = averagex2 / n;

            double sumxx = -n * averagex * averagex;
            double sumxy = -n * averagex * averagey;
            double sumx2y = -n * averagex2 * averagey;
            double sumxx2 = -n * averagex * averagex2;
            double sumx2x2 = -n * averagex2 * averagex2; ;

            for (int i = 0; i < x.Count; i++)
            {
                sumxx += (x[i] * x[i]);
                sumxy += (x[i] * y[i]);
                sumx2y += (x[i] * x[i] * y[i]);
                sumxx2 += Math.Pow(x[i], 3);
                sumx2x2 += Math.Pow(x[i], 4);
            }

            a = ((sumx2y * sumxx) - (sumxy * sumxx2)) / ((sumxx * sumx2x2) - Math.Pow(sumxx2, 2));
            b = ((sumxy * sumx2x2) - (sumx2y * sumxx2)) / ((sumxx * sumx2x2) - Math.Pow(sumxx2, 2));
            c = averagey - b * averagex - a * averagex2;

            double SSE = 0;
            double SST = 0;
            for (int i = 0; i < x.Count; i++)
            {
                SSE += Math.Pow((y[i] - c - b * x[i] - a * x[i] * x[i]), 2);
                SST += Math.Pow((y[i] - averagey), 2);
            }
            Rsquared = 1 - SSE / SST;
        }

        public static double QmaxJones(string fluidtype, double C, double D, double Pws)
        {
            if (fluidtype == "gas")
            {
                if (D > 0)
                {
                    return (-C + Math.Sqrt(C * C + 4 * D * Pws * Pws)) / (2 * D);
                }
                else
                {
                    return Pws * Pws / C;
                }
            }
            else
            {
                if (!(D == 0))
                {
                    return (-C + Math.Sqrt(C * C + 4 * D * Pws)) / (2 * D);
                }
                else
                {
                    return Pws / C;
                }
            }
        }

        // relative permeability correction, 2phase 
        /// <summary>
        /// Oil relative permeability in 2 phase Oil and water flow at a given water saturation
        /// </summary>
        /// <param name="Sw">water saturation</param>
        /// <returns>relative permeability</returns>
        public static double OilRelPerm(TFluidRelativePermeabilityProperty RelPermOil, TFluidRelativePermeabilityProperty RelPermWater, double Sw)
        {
            double Swr = RelPermWater.ResidualSaturation;
            double Sor = RelPermOil.ResidualSaturation;
            double no = RelPermOil.CoreyExponent;
            double Kromax = RelPermOil.EndpointRelativePermeability;
            double SoD = (1 - Sw - Sor) / (1 - Swr - Sor);
            double Kro = Kromax * Math.Pow(SoD, no);
            return Kro;
        }
       
        /// <summary>
        /// waterrelative permeability in 2 phase Oil and water flow at a given water saturation
        /// </summary>
        /// <param name="Sw">water saturation</param>
        /// <returns>relative permeability</returns>
        public static double WaterRelPerm(TFluidRelativePermeabilityProperty RelPermOil, TFluidRelativePermeabilityProperty RelPermWater, double Sw)
        {
            double Swr = RelPermWater.ResidualSaturation;
            double Sor = RelPermOil.ResidualSaturation;
            double nw = RelPermWater.CoreyExponent;
            double Krwmax = RelPermWater.EndpointRelativePermeability;
            double SwD = (Sw - Swr) / (1 - Swr - Sor);
            double Krw = Krwmax * Math.Pow(SwD, nw);
            return Krw;
        }
        
        public static double WaterFractionalFlow(TWellProperty well, double Sw, double VisOil, double VisWater)
        {
            TFluidRelativePermeabilityProperty RelPermOil = well.OilRelativeProperty;
            TFluidRelativePermeabilityProperty RelPermWater = well.WaterRelativeProperty;
            double Kro = OilRelPerm(RelPermOil, RelPermWater, Sw);
            double Krw = WaterRelPerm(RelPermOil, RelPermWater, Sw);
            double Fw = 1 / (1 + (Kro * VisWater) / (Krw * VisOil));
            return Fw;
        }

        /// <summary>
        /// estimates water saturation that gives the input WaterCut with simple darcy law IPR model
        /// </summary>
        /// <param name="RelPermOil"></param>
        /// <param name="RelPermWater"></param>
        /// <param name="WC">water cut (percent)</param>
        /// <param name="VisOil">vicousity, cp</param>
        /// <param name="VisWater">viscpusity, cp</param>
        /// <returns>water saturation</returns>
        /// <exception cref="ArgumentException"></exception>
        public static double WaterSaturation(TWellProperty well, double WC, double VisOil, double VisWater, double Bo, double Bw)
        {

            WC = WC / 100;
            double Swmin = well.WaterRelativeProperty.ResidualSaturation + 0.00001;
            double fwmin = WaterCut(Swmin, well, VisOil, VisWater, Bo, Bw) - WC;
            double Swmax = 1 - well.OilRelativeProperty.ResidualSaturation - 0.00001;
            double fwmax = WaterCut(Swmax, well, VisOil, VisWater, Bo, Bw) - WC;
            double Swmid = (Swmax + Swmin) * 0.5;
            double fwmid = WaterCut(Swmid, well, VisOil, VisWater, Bo, Bw) - WC;
            double Sw = 0;

            while ((Swmax - Swmin) > 0.001)
            {
                Sw = Swmid;
                if (fwmid * fwmin < 0)
                {
                    fwmax = fwmid;
                    Swmax = Swmid;
                    Swmid = (Swmax + Swmin) * 0.5;
                    fwmid = WaterCut(Swmid, well, VisOil, VisWater, Bo, Bw) - WC;
                }
                else if (fwmid * fwmax < 0)
                {
                    fwmin = fwmid;
                    Swmin = Swmid;
                    Swmid = (Swmax + Swmin) * 0.5;
                    fwmid = WaterCut(Swmid, well, VisOil, VisWater, Bo, Bw) - WC;
                }
                else if (Math.Abs(fwmin) < 0.005)
                {
                    Sw = Swmin;
                    break;
                }
                else if (Math.Abs(fwmax) < 0.005)
                {
                    Sw = Swmax;
                    break;
                }
                else if (Math.Abs(fwmid) < 0.001)
                {
                    Sw = Swmid;
                    break;
                }
                else
                {
                    throw new ArgumentException("Invalid Sw interval");
                }
            }
            return Sw;
        }
        
        public static double WaterCut(double Sw, TWellProperty well, double VisOil, double VisWater, double Bo, double Bw)
        {
            TFluidRelativePermeabilityProperty RelPermOil = well.OilRelativeProperty;
            TFluidRelativePermeabilityProperty RelPermWater = well.WaterRelativeProperty;
            double Kro = OilRelPerm(RelPermOil, RelPermWater, Sw);
            double Krw = WaterRelPerm(RelPermOil, RelPermWater, Sw);
            double WC = 1 / (1 + (Kro * VisWater * Bw) / (Krw * VisOil * Bo));
            return WC;
        }

        // relative permeability correction, 3phase 
        /// <summary>
        /// estimates water and gas saturation that give the input WaterCut and GOR with simple darcy law IPR model
        /// </summary>
        /// <param name="well"></param>
        /// <param name="WaterCut">watercut (percent)</param>
        /// <param name="GOR">GOR (scf/STB)</param>
        /// <param name="VisGas">viscousity, cp</param>
        /// <param name="VisOil">viscousity, cp</param>
        /// <param name="VisWater">viscousity, cp</param>
        /// <param name="Bg">gas formation volume factor</param>
        /// <param name="Bo">oil formation volume factor</param>
        /// <param name="Bw">water formation volume factor</param>
        /// <param name="Sw">estimated water saturation</param>
        /// <param name="So">estimated oil saturation</param>
        public static void WaterOilSaturationThreePhase(TWellProperty well, double WaterCut, double GOR, TFluidProperty fluid, out double Sw, out double So)
        {

            double VisGas = fluid.Gas.Viscosity;
            double VisOil = fluid.Oil.Viscosity;
            double VisWater = fluid.Water.Viscosity;
            double Bo = fluid.Oil.FVF;
            double Bw = fluid.Water.FVF;
            double Bg = fluid.Gas.FVF;
            WaterCut = WaterCut / 100;
            GOR = GOR / 5.614583303523215;

            double SwOld = well.WaterRelativeProperty.ResidualSaturation + (1 - well.WaterRelativeProperty.ResidualSaturation) * 0.05;
            double SgOld = well.GasRelativeProperty.ResidualSaturation + (1 - well.GasRelativeProperty.ResidualSaturation) * 0.25;
            double SoOld = 1 - SwOld - SgOld;
            double Tolerance = 0.001;
            double errorSw, errorWC, errorGOR;
            double error = 1;
            double Swnew = SwOld;
            double Sonew = SoOld;
            double JacobianDeterminant, WCOld, GOROLd;
            double iteration = 0;
            while (error > Tolerance)
            {
                SgOld = 1 - SwOld - SoOld;
                if (SgOld < well.GasRelativeProperty.ResidualSaturation || SwOld < well.WaterRelativeProperty.ResidualSaturation || SoOld < well.OilRelativeProperty.ResidualSaturation || SoOld > 1 || SwOld > 1)
                {
                    SgOld = well.GasRelativeProperty.ResidualSaturation + 0.01 * iteration*(1- well.WaterRelativeProperty.ResidualSaturation- well.OilRelativeProperty.ResidualSaturation);
                    SwOld = well.WaterRelativeProperty.ResidualSaturation + 0.01 * iteration*(1- well.GasRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation);
                    SoOld = 1 - SgOld - SwOld;
                }
                double dWCdSw = dWC_dSw(SwOld, SoOld, well, fluid);
                double dWCdSo = dWC_dSo(SwOld, SoOld, well, fluid);
                double dGORdSo = dGOR_dSo(SwOld, SoOld, well, fluid);
                double dGORdSw = dGOR_dSw(SwOld, SoOld, well, fluid);
                JacobianDeterminant = dWCdSw * dGORdSo - dWCdSo * dGORdSw;
                WCOld = WaterCutThreePhase(SwOld, SoOld, well, fluid) - WaterCut;//
                GOROLd = GORThreePhase(SwOld, SoOld, well, fluid) - GOR;//
                Swnew = SwOld - (WCOld * dGORdSo - GOROLd * dWCdSo) / JacobianDeterminant;
                Sonew = SoOld - (GOROLd * dWCdSw - WCOld * dGORdSw) / JacobianDeterminant;
                errorSw = (Sonew - SoOld) * (Sonew - SoOld) + (Swnew - SwOld) * (Swnew - SwOld);
                if (WaterCut < 0.1)
                {
                    errorWC = Math.Abs(WaterCutThreePhase(Swnew, Sonew, well, fluid) - WaterCut);
                }
                else
                {
                    errorWC = Math.Abs(WaterCutThreePhase(Swnew, Sonew, well, fluid) - WaterCut) / WaterCut;
                }
                if (GOR < 0.1)
                {
                    errorGOR = Math.Abs(GORThreePhase(Swnew, Sonew, well, fluid) - GOR);
                }
                else
                {
                    errorGOR = Math.Abs(GORThreePhase(Swnew, Sonew, well, fluid) - GOR) / GOR;
                }
                error = errorGOR + errorWC + errorSw;
                iteration++;
                SwOld = Swnew;
                SoOld = Sonew;
                if (iteration > 100)
                {
                    break;
                }
            }
            So = Sonew;
            Sw = Swnew;
        }
        /// <summary>
        /// Oil relative permeability in 3 phase Oil, water and gas flow at a given oil saturation
        /// </summary>
        /// <returns>Oil relative permeability</returns>
        public static double OilRelPermThreePhase(TFluidRelativePermeabilityProperty RelPermOil, TFluidRelativePermeabilityProperty RelPermWater, TFluidRelativePermeabilityProperty RelPermGas, double So)
        {
            double Swr = RelPermWater.ResidualSaturation;
            double Sor = RelPermOil.ResidualSaturation;
            double Sgr = RelPermGas.ResidualSaturation;
            double no = RelPermOil.CoreyExponent;
            double Kromax = RelPermOil.EndpointRelativePermeability;
            double SoD = (So - Sor) / (1 - Swr - Sor - Sgr);
            double Kro = Kromax * Math.Pow(SoD, no);
            if (So <= Sor)
            {
                Kro = 1e-12;
            }
            else if (So > 1 - Sor - Swr)
            {
                Kro = 1;
            }

            if (double.IsNaN(Kro))
            {
                Kro = 1e-12;
            }
            return Kro;
        }
        /// <summary>
        /// water relative permeability in 3 phase Oil, water and gas flow at a given water saturation
        /// </summary>
        /// <returns>water relative permeability</returns>
        public static double WaterRelPermThreePhase(TFluidRelativePermeabilityProperty RelPermOil, TFluidRelativePermeabilityProperty RelPermWater, TFluidRelativePermeabilityProperty RelPermGas, double Sw)
        {
            double Swr = RelPermWater.ResidualSaturation;
            double Sor = RelPermOil.ResidualSaturation;
            double Sgr = RelPermGas.ResidualSaturation;
            double nw = RelPermWater.CoreyExponent;
            double Krwmax = RelPermWater.EndpointRelativePermeability;
            double SwD = (Sw - Swr) / (1 - Swr - Sor - Sgr);
            double Krw = Krwmax * Math.Pow(SwD, nw);
            if (Sw <= Swr)
            {
                Krw = 1e-12;
            }
            else if (Sw > 1 - Sor - Sgr)
            {
                Krw = 1;
            }
            if (double.IsNaN(Krw))
            {
                Krw = 1e-12;
            }
            return Krw;
        }
        /// <summary>
        /// gas relative permeability in 3 phase Oil, water and gas flow at a given gas saturation
        /// </summary>
        /// <returns>gas relative permeability</returns>
        public static double GasRelPermThreePhase(TFluidRelativePermeabilityProperty RelPermOil, TFluidRelativePermeabilityProperty RelPermWater, TFluidRelativePermeabilityProperty RelPermGas, double Sg)
        {
            double Swr = RelPermWater.ResidualSaturation;
            double Sor = RelPermOil.ResidualSaturation;
            double Sgr = RelPermGas.ResidualSaturation;
            double ng = RelPermGas.CoreyExponent;
            double Krgmax = RelPermGas.EndpointRelativePermeability;
            double SgD = (Sg - Sgr) / (1 - Swr - Sor - Sgr);
            double Krg = Krgmax * Math.Pow(SgD, ng);
            if (Sg <= Sgr)
            {
                Krg = 1e-12;
            }
            else if (Sg > 1 - Sor - Swr)
            {
                Krg = 1;
            }
            if (double.IsNaN(Krg))
            {
                Krg = 1e-12;
            }
            return Krg;
        }
        public static double WaterCutThreePhase(double Sw, double So, TWellProperty well, TFluidProperty fluid)
        {
            TFluidRelativePermeabilityProperty RelPermOil = well.OilRelativeProperty;
            TFluidRelativePermeabilityProperty RelPermWater = well.WaterRelativeProperty;
            TFluidRelativePermeabilityProperty RelPermGas = well.GasRelativeProperty;
            double Kro = OilRelPermThreePhase(RelPermOil, RelPermWater, RelPermGas, So);
            double Krw = WaterRelPermThreePhase(RelPermOil, RelPermWater, RelPermGas, Sw);
            double WC = 1 / (1 + (Kro * fluid.Water.Viscosity * fluid.Water.FVF) / (Krw * fluid.Oil.Viscosity * fluid.Oil.FVF));
            return WC;
        }
        public static void OilWaterGasMobilitythreephase(double Sw, double So, TWellProperty well, TFluidProperty fluid, out double Mo, out double Mw, out double Mg)
        {
            double Sg = 1 - So - Sw;
            double Kro = OilRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, So);
            double Krw = WaterRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, Sw);
            double Krg = WaterRelPermThreePhase(well.OilRelativeProperty, well.WaterRelativeProperty, well.GasRelativeProperty, Sg);
            Mo = Kro / (fluid.Oil.FVF * fluid.Oil.Viscosity);
            Mw = Krw / (fluid.Water.Viscosity * fluid.Water.FVF);
            Mg = Krg / (fluid.Gas.Viscosity * fluid.Gas.FVF);
        }
        public static double GORThreePhase(double Sw, double So, TWellProperty well, TFluidProperty fluid)
        {
            double Sg = 1 - So - Sw;
            if (Sg < well.GasRelativeProperty.ResidualSaturation)
            {
                Sg = well.GasRelativeProperty.ResidualSaturation;
            }
            TFluidRelativePermeabilityProperty RelPermOil = well.OilRelativeProperty;
            TFluidRelativePermeabilityProperty RelPermWater = well.WaterRelativeProperty;
            TFluidRelativePermeabilityProperty RelPermGas = well.GasRelativeProperty;
            double Kro = OilRelPermThreePhase(RelPermOil, RelPermWater, RelPermGas, So);
            double Krg = GasRelPermThreePhase(RelPermOil, RelPermWater, RelPermGas, Sg);
            double GOR = (Krg * fluid.Oil.Viscosity * fluid.Oil.FVF) / (Kro * fluid.Gas.Viscosity * fluid.Gas.FVF);
            if (double.IsNaN(GOR))
            {
                GOR = 10000000;
            }
            return GOR;
        }
        public static double dGOR_dSo(double Sw, double So, TWellProperty well, TFluidProperty fluid)
        {
            double SoPluse = So + 0.0025;
            if (So >= 1 - well.GasRelativeProperty.ResidualSaturation - well.WaterRelativeProperty.ResidualSaturation - 0.01)
            {
                SoPluse = So - 0.0025;
            }
            double GORPluse = GORThreePhase(Sw, SoPluse, well, fluid);
            double GOR = GORThreePhase(Sw, So, well, fluid);
            return (GORPluse - GOR) / (SoPluse - So);
        }
        public static double dGOR_dSw(double Sw, double So, TWellProperty well, TFluidProperty fluid)
        {
            double SwPluse = Sw + 0.0025;
            if (Sw >= 1 - well.GasRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation - 0.01)
            {
                SwPluse = Sw - 0.0025;
            }
            double GORPluse = GORThreePhase(SwPluse, So, well, fluid);
            double GOR = GORThreePhase(Sw, So, well, fluid);
            return (GORPluse - GOR) / (SwPluse - Sw);
        }
        public static double dWC_dSw(double Sw, double So, TWellProperty well, TFluidProperty fluid)
        {
            double SwPluse = Sw + 0.0025;
            if (Sw >= 1 - well.GasRelativeProperty.ResidualSaturation - well.OilRelativeProperty.ResidualSaturation - 0.02)
            {
                SwPluse = Sw - 0.0025;
            }
            double WCPluse = WaterCutThreePhase(SwPluse, So, well, fluid);
            double WC = WaterCutThreePhase(Sw, So, well, fluid);
            return (WCPluse - WC) / (SwPluse - Sw);
        }
        public static double dWC_dSo(double Sw, double So, TWellProperty well, TFluidProperty fluid)
        {
            double SoPluse = So + 0.0025;
            if (So >= 1 - well.GasRelativeProperty.ResidualSaturation - well.WaterRelativeProperty.ResidualSaturation - 0.02)
            {
                SoPluse = So - 0.0025;
            }
            double WCPluse = WaterCutThreePhase(Sw, SoPluse, well, fluid);
            double WC = WaterCutThreePhase(Sw, So, well, fluid);
            return (WCPluse - WC) / (SoPluse - So);
        }

        /// <summary>
        /// correct resrvoir permeability in compaction model
        /// </summary>
        /// <param name="reservoir"></param>
        /// <param name="N"></param>
        /// <returns>corrected resrvoir permeability, unit:same as input permeability unit</returns>        
        public static double CompactionPermeability(TReservoirProperties reservoir, double N)
        {
            // compressibility unit 1/psi
            // pressure psi
            // permeability unit : does not matter
            double Permeability = reservoir.Permeability;
            if (reservoir.CompactionPermeabilityReductionModel)
            {
                Permeability = reservoir.Permeability * Math.Pow(1 - reservoir.Compresibility * (reservoir.InitialPressure - reservoir.Pressure), N);
            }
            return Permeability;
        }

        public static List<double> GeneratePressureList(double bubblePressure, double reservoirPressure)
        {
            List<double> pList = new List<double>();
            if (bubblePressure > reservoirPressure)
            {
                pList = TMathOperations.GenerateLineaeSpace(20, reservoirPressure, 0);
            }
            else
            {
                pList.AddRange(TMathOperations.GenerateLineaeSpace(5, reservoirPressure, bubblePressure));
                pList.AddRange(TMathOperations.GenerateLineaeSpace(15, bubblePressure, 0));
            }
            return pList;
        }
    }
}
