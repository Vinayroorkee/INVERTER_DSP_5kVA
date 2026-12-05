# INVERTER_DSP_5kVA
GFL converter control using DSP Controller 
parameters: GFL: Vdc=700 V, Vac: 400 V (rms), 325  (peak to peak), at 50 Hz;

/* =============================================================================
 *  vsi_control.c
 *  Control core for the grid-following 3-phase 2-level VSI:
 *    ADC scaling -> Clarke/Park -> SRF-PLL -> P/Q -> id_ref, iq_ref -> dq PI current
 *    control with feed-forward & decoupling -> inverse Park -> SVPWM duties,
 *    plus protection and the start/stop state machine.
 *
 *  Plant model (per phase, current i defined OUT of the inverter into the grid):
 *      v_inv = v_grid + R i + L di/dt
 *  In the PLL-synchronous dq frame:
 *      v_inv_d = v_d + R i_d + L di_d/dt - wL i_q
 *      v_inv_q = v_q + R i_q + L di_q/dt + wL i_d
 *  so the controller output is
 *      v_inv_d* = PI(id* - id) + v_d - wL i_q
 *      v_inv_q* = PI(iq* - iq) + v_q + wL i_d
 *
 *  Power (amplitude-invariant transform):
 *      P = 1.5 (v_d i_d + v_q i_q),   Q = 1.5 (v_q i_d - v_d i_q)
 *  With the PLL locked (v_q = 0):  id* = 2P/(3 v_d),  iq* = -2Q/(3 v_d)
 * ============================================================================= */
#include <math.h>
#include "vsi_control.h"

/* Place the time-critical functions in RAM on the C2000 (copied from flash by
 * Device_init() when built with _FLASH).                                        */
#ifdef __TMS320C28XX__
#pragma CODE_SECTION(VSI_step, ".TI.ramfunc")
#endif

/* ------------------------------ small helpers ----------------------------- */
static inline float clampf(float x, float lo, float hi)
{
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

/* first-order low-pass coefficient for cut-off fc at sample time Ts */
#define LPF_K(fc)   ((VSI_2PI * (fc) * VSI_TS) / (1.0f + VSI_2PI * (fc) * VSI_TS))

static inline float lpf(float y, float x, float k) { return y + k * (x - y); }

static inline float slew(float y, float target, float max_step)
{
    float d = target - y;
    if (d >  max_step) d =  max_step;
    if (d < -max_step) d = -max_step;
    return y + d;
}

static void pi_init(VSI_PiCtrl *pi, float kp, float ki, float lim)
{
    pi->kp = kp;
    pi->ki = ki;
    pi->integ = 0.0f;
    pi->integ_min = -lim;
    pi->integ_max =  lim;
}

/* proportional + integral output (integrator NOT updated here) */
static inline float pi_out(const VSI_PiCtrl *pi, float err)
{
    return pi->kp * err + pi->integ;
}

/* integrator update; skipped when the output is saturated (clamping anti-windup) */
static inline void pi_integrate(VSI_PiCtrl *pi, float err, bool saturated)
{
    if (!saturated)
    {
        pi->integ = clampf(pi->integ + pi->ki * VSI_TS * err, pi->integ_min, pi->integ_max);
    }
}

/* ------------------------------ PLL --------------------------------------- */
static void pll_init(VSI_PLL *p)
{
    p->theta   = 0.0f;
    p->omega   = VSI_W_NOM;
    p->freq_hz = VSI_F_NOM;
    p->err     = 0.0f;
    pi_init(&p->pi, VSI_PLL_KP, VSI_PLL_KI, VSI_PLL_DW_MAX);
    p->lock_cnt = 0U;
    p->locked   = false;
}

/* SRF-PLL: drives v_q to zero. Inputs are v_d, v_q computed with the CURRENT
 * theta; the function advances theta to the next sample.                     */
static void pll_update(VSI_PLL *p, float vd, float vq)
{
    float mag = sqrtf(vd * vd + vq * vq);

    /* normalise -> error ≈ sin(theta_grid - theta) independent of amplitude */
    p->err = (mag > 0.1f * VSI_VPH_PK) ? (vq / mag) : 0.0f;

    float dw = pi_out(&p->pi, p->err);
    pi_integrate(&p->pi, p->err, false);           /* integrator itself is clamped */
    dw = clampf(dw, -2.0f * VSI_PLL_DW_MAX, 2.0f * VSI_PLL_DW_MAX);

    p->omega = VSI_W_NOM + dw;
    p->theta += p->omega * VSI_TS;
    if (p->theta >= VSI_2PI) p->theta -= VSI_2PI;
    if (p->theta <  0.0f)    p->theta += VSI_2PI;

    p->freq_hz = lpf(p->freq_hz, p->omega * (1.0f / VSI_2PI), LPF_K(VSI_PLL_FREQ_LPF_HZ));

    /* lock detector with hysteresis: declare lock after |err| < LOCK_VQ for
     * LOCK_CNT samples; drop lock only if |err| > UNLOCK_VQ or voltage collapses.
     * Frequency range is supervised separately by the protection.          */
    if ((fabsf(p->err) < VSI_PLL_LOCK_VQ) && (mag > 0.5f * VSI_VPH_PK))
    {
        if (p->lock_cnt < VSI_PLL_LOCK_CNT) p->lock_cnt++;
        else p->locked = true;
    }
    else
    {
        p->lock_cnt = 0U;
        if ((fabsf(p->err) > VSI_PLL_UNLOCK_VQ) || (mag < 0.3f * VSI_VPH_PK))
            p->locked = false;
    }
}

/* ------------------------------ SVPWM ------------------------------------- */
/* Min-max (zero-sequence) injection: mathematically identical to symmetric
 * space-vector PWM, extends the linear range to |v_ph| = Vdc/sqrt(3).
 * Inputs: phase voltage references w.r.t. grid neutral. Output: duty 0..1.   */
static void svpwm(float va, float vb, float vc, float vdc, float duty[3])
{
    float vmax = fmaxf(va, fmaxf(vb, vc));
    float vmin = fminf(va, fminf(vb, vc));
    float voff = -0.5f * (vmax + vmin);
    float inv  = 1.0f / fmaxf(vdc, 1.0f);

    duty[0] = clampf(0.5f + (va + voff) * inv, VSI_DUTY_MIN, VSI_DUTY_MAX);
    duty[1] = clampf(0.5f + (vb + voff) * inv, VSI_DUTY_MIN, VSI_DUTY_MAX);
    duty[2] = clampf(0.5f + (vc + voff) * inv, VSI_DUTY_MIN, VSI_DUTY_MAX);
}

/* --------------------------------------------------------------------------- */
static void controllers_reset(VSI_Handle *h)
{
    float vlim = VSI_VDC_NOM * VSI_INV_SQRT3;
    pi_init(&h->pi_id, VSI_CC_KP, VSI_CC_KI, vlim);
    pi_init(&h->pi_iq, VSI_CC_KP, VSI_CC_KI, vlim);
    h->p_ref = 0.0f;   h->q_ref = 0.0f;
    h->id_ref = 0.0f;  h->iq_ref = 0.0f;
    h->vinv_d = 0.0f;  h->vinv_q = 0.0f;
    h->duty[0] = h->duty[1] = h->duty[2] = 0.5f;
}

static void enter_state(VSI_Handle *h, VSI_State s)
{
    h->state = s;
    h->state_cnt = 0U;
}

void VSI_trip(VSI_Handle *h, uint32_t code)
{
    h->fault_code     |= code;
    h->pwm_enable      = false;     /* HAL forces the trip zone immediately */
    h->contactor_close = false;
    h->duty[0] = h->duty[1] = h->duty[2] = 0.5f;
    enter_state(h, VSI_ST_FAULT);
}

void VSI_init(VSI_Handle *h)
{
    /* sensor calibration defaults from vsi_config.h */
    h->cal.va.gain  = VSI_VA_GAIN;   h->cal.va.offset  = VSI_VA_OFFSET;
    h->cal.vb.gain  = VSI_VB_GAIN;   h->cal.vb.offset  = VSI_VB_OFFSET;
    h->cal.vc.gain  = VSI_VC_GAIN;   h->cal.vc.offset  = VSI_VC_OFFSET;
    h->cal.ia.gain  = VSI_IA_GAIN;   h->cal.ia.offset  = VSI_IA_OFFSET;
    h->cal.ib.gain  = VSI_IB_GAIN;   h->cal.ib.offset  = VSI_IB_OFFSET;
    h->cal.ic.gain  = VSI_IC_GAIN;   h->cal.ic.offset  = VSI_IC_OFFSET;
    h->cal.vdc.gain = VSI_VDC_GAIN;  h->cal.vdc.offset = VSI_VDC_OFFSET;

    h->va = h->vb = h->vc = 0.0f;
    h->ia = h->ib = h->ic = 0.0f;
    h->vdc = 0.0f;  h->vdc_filt = 0.0f;
    h->v_d_filt = VSI_VPH_PK;
    h->p_meas = 0.0f;  h->q_meas = 0.0f;

    pll_init(&h->pll);
    controllers_reset(h);

    h->cmd.run = false;
    h->cmd.fault_reset = false;
    h->cmd.p_ref_W = 0.0f;
    h->cmd.q_ref_var = 0.0f;

    for (int k = 0; k < 6; k++) h->acc[k] = 0.0f;
    h->acc_n = 0U;

    h->fault_code = 0U;
    h->grid_bad_cnt = 0U;
    h->isr_count = 0U;
    h->pwm_enable = false;
    h->contactor_close = false;
    enter_state(h, VSI_ST_OFFSET_CAL);
}

/* ------------------------------ protection -------------------------------- */
/* returns true when grid voltage and frequency are inside the limits */
static bool grid_ok(const VSI_Handle *h)
{
    float vpu = h->v_d_filt * (1.0f / VSI_VPH_PK);
    return (vpu < VSI_VG_OV_PU) && (vpu > VSI_VG_UV_PU) &&
           (h->pll.freq_hz > VSI_F_MIN_HZ) && (h->pll.freq_hz < VSI_F_MAX_HZ);
}

static void protection(VSI_Handle *h, bool hw_trip)
{
    uint32_t f = 0U;

    /* --- always active once offsets are known --- */
    if (fabsf(h->ia) > VSI_OC_TRIP_PK) f |= VSI_FLT_OC_A;
    if (fabsf(h->ib) > VSI_OC_TRIP_PK) f |= VSI_FLT_OC_B;
    if (fabsf(h->ic) > VSI_OC_TRIP_PK) f |= VSI_FLT_OC_C;
    if (h->vdc > VSI_VDC_OV_TRIP)      f |= VSI_FLT_VDC_OV;   /* raw value: fast */
    if (hw_trip)                       f |= VSI_FLT_HW_TRIP;

    /* --- only while connected / switching --- */
    bool active = (h->state == VSI_ST_CONNECTING) || (h->state == VSI_ST_RUN) ||
                  (h->state == VSI_ST_STOPPING);
    if (active)
    {
        if (h->vdc_filt < VSI_VDC_UV_TRIP) f |= VSI_FLT_VDC_UV;

        if (!grid_ok(h) || !h->pll.locked)
        {
            if (++h->grid_bad_cnt >= VSI_GRID_FLT_CNT)
            {
                float vpu = h->v_d_filt * (1.0f / VSI_VPH_PK);
                if (vpu >= VSI_VG_OV_PU) f |= VSI_FLT_GRID_OV;
                if (vpu <= VSI_VG_UV_PU) f |= VSI_FLT_GRID_UV;
                if ((h->pll.freq_hz <= VSI_F_MIN_HZ) || (h->pll.freq_hz >= VSI_F_MAX_HZ))
                    f |= VSI_FLT_FREQ;
                if (!h->pll.locked) f |= VSI_FLT_PLL_LOSS;
            }
        }
        else
        {
            h->grid_bad_cnt = 0U;
        }
    }
    else
    {
        h->grid_bad_cnt = 0U;
    }

    if (f != 0U)
    {
        VSI_trip(h, f);
    }
}

/* --------------------------- current control ------------------------------ */
static void current_control(VSI_Handle *h)
{
    /* 1. P/Q -> id*, iq*  (divide by filtered v_d, floored to avoid blow-up) */
    float vd = fmaxf(h->v_d_filt, 0.5f * VSI_VPH_PK);
    float id_ref = (2.0f / 3.0f) * h->p_ref / vd;
    float iq_ref = -(2.0f / 3.0f) * h->q_ref / vd;

    /* 2. current magnitude limit (scale both axes, keeps P/Q ratio) */
    float imag = sqrtf(id_ref * id_ref + iq_ref * iq_ref);
    if (imag > VSI_I_LIMIT_PK)
    {
        float k = VSI_I_LIMIT_PK / imag;
        id_ref *= k;
        iq_ref *= k;
    }
    h->id_ref = id_ref;
    h->iq_ref = iq_ref;

    /* 3. PI + grid-voltage feed-forward + wL cross-coupling compensation */
    float wL  = h->pll.omega * VSI_L_FILT;
    float e_d = id_ref - h->i_d;
    float e_q = iq_ref - h->i_q;

    float vd_ref = pi_out(&h->pi_id, e_d) + h->v_d - wL * h->i_q;
    float vq_ref = pi_out(&h->pi_iq, e_q) + h->v_q + wL * h->i_d;

    /* 4. circular voltage limit = SVPWM linear range, scaled with actual Vdc */
    float vmax = VSI_VMOD_MAX * h->vdc_filt;
    float vmag = sqrtf(vd_ref * vd_ref + vq_ref * vq_ref);
    bool  sat  = false;
    if (vmag > vmax)
    {
        float k = vmax / vmag;
        vd_ref *= k;
        vq_ref *= k;
        sat = true;
    }
    pi_integrate(&h->pi_id, e_d, sat);     /* clamping anti-windup */
    pi_integrate(&h->pi_iq, e_q, sat);

    h->vinv_d  = vd_ref;
    h->vinv_q  = vq_ref;
    h->m_index = vmag / fmaxf(h->vdc_filt * VSI_INV_SQRT3, 1.0f);

    /* 5. inverse Park with angle advanced by 1.5 Ts (ISR + PWM update delay) */
    float th = h->pll.theta + VSI_DELAY_COMP * h->pll.omega * VSI_TS;
    float s = sinf(th), c = cosf(th);
    float va, vb;
    VSI_ipark(vd_ref, vq_ref, s, c, &va, &vb);
    VSI_iclarke(va, vb, &h->vinv_a, &h->vinv_b, &h->vinv_c);

    /* 6. SVPWM */
    svpwm(h->vinv_a, h->vinv_b, h->vinv_c, h->vdc_filt, h->duty);
}

/* =========================================================================== */
/*                       ONE CONTROL PERIOD (from ADC ISR)                      */
/* =========================================================================== */
void VSI_step(VSI_Handle *h, const VSI_AdcRaw *raw, bool hw_trip)
{
    h->isr_count++;

    /* ---------- 1. ADC counts -> physical units ---------- */
    h->va  = ((float)raw->va  - h->cal.va.offset)  * h->cal.va.gain;
    h->vb  = ((float)raw->vb  - h->cal.vb.offset)  * h->cal.vb.gain;
    h->vc  = ((float)raw->vc  - h->cal.vc.offset)  * h->cal.vc.gain;
    h->ia  = ((float)raw->ia  - h->cal.ia.offset)  * h->cal.ia.gain;
    h->ib  = ((float)raw->ib  - h->cal.ib.offset)  * h->cal.ib.gain;
    h->ic  = ((float)raw->ic  - h->cal.ic.offset)  * h->cal.ic.gain;
    h->vdc = ((float)raw->vdc - h->cal.vdc.offset) * h->cal.vdc.gain;
    h->vdc_filt = lpf(h->vdc_filt, h->vdc, LPF_K(VSI_VDC_FILT_HZ));

    /* ---------- 2. Clarke ---------- */
    VSI_clarke(h->va, h->vb, h->vc, &h->v_alpha, &h->v_beta);
    VSI_clarke(h->ia, h->ib, h->ic, &h->i_alpha, &h->i_beta);

    /* ---------- 3. Park with the PLL angle of THIS sample ---------- */
    h->sin_th = sinf(h->pll.theta);
    h->cos_th = cosf(h->pll.theta);
    VSI_park(h->v_alpha, h->v_beta, h->sin_th, h->cos_th, &h->v_d, &h->v_q);
    VSI_park(h->i_alpha, h->i_beta, h->sin_th, h->cos_th, &h->i_d, &h->i_q);

    /* ---------- 4. PLL (advances theta for the next sample) ---------- */
    pll_update(&h->pll, h->v_d, h->v_q);
    h->v_d_filt = lpf(h->v_d_filt, h->v_d, LPF_K(VSI_VD_FILT_HZ));

    /* ---------- 5. measured power ---------- */
    {
        float p = 1.5f * (h->v_d * h->i_d + h->v_q * h->i_q);
        float q = 1.5f * (h->v_q * h->i_d - h->v_d * h->i_q);
        h->p_meas = lpf(h->p_meas, p, LPF_K(VSI_PQ_MEAS_FILT_HZ));
        h->q_meas = lpf(h->q_meas, q, LPF_K(VSI_PQ_MEAS_FILT_HZ));
    }

    /* ---------- 6. protection (not during offset calibration) ---------- */
    if ((h->state != VSI_ST_OFFSET_CAL) && (h->state != VSI_ST_INIT) &&
        (h->state != VSI_ST_FAULT))
    {
        protection(h, hw_trip);
    }

    /* ---------- 7. state machine ---------- */
    h->state_cnt++;
    switch (h->state)
    {
    case VSI_ST_INIT:
        VSI_init(h);
        break;

    case VSI_ST_OFFSET_CAL:
        h->pwm_enable = false;
        h->contactor_close = false;
        h->acc[0] += raw->va;  h->acc[1] += raw->vb;  h->acc[2] += raw->vc;
        h->acc[3] += raw->ia;  h->acc[4] += raw->ib;  h->acc[5] += raw->ic;
        if (++h->acc_n >= VSI_OFFSET_CAL_SAMPLES)
        {
            float n = (float)h->acc_n;
            float off[6];
            bool ok = true;
            for (int k = 0; k < 6; k++)
            {
                off[k] = h->acc[k] / n;
                if (fabsf(off[k] - VSI_ADC_MID_COUNTS) > VSI_OFFSET_CAL_TOL) ok = false;
            }
            if (ok)
            {
                h->cal.va.offset = off[0];  h->cal.vb.offset = off[1];  h->cal.vc.offset = off[2];
                h->cal.ia.offset = off[3];  h->cal.ib.offset = off[4];  h->cal.ic.offset = off[5];
                enter_state(h, VSI_ST_WAIT_GRID);
            }
            else
            {
                VSI_trip(h, VSI_FLT_OFFSET_CAL);
            }
        }
        break;

    case VSI_ST_WAIT_GRID:
        h->pwm_enable = false;
        h->contactor_close = false;
        if (!(h->pll.locked && grid_ok(h) &&
              (h->vdc_filt > VSI_VDC_START_MIN) && (h->vdc_filt < VSI_VDC_START_MAX)))
        {
            h->state_cnt = 0U;                      /* restart the qualification timer */
        }
        else if (h->state_cnt >= VSI_READY_DELAY_CNT)
        {
            enter_state(h, VSI_ST_READY);
        }
        break;

    case VSI_ST_READY:
        if (!(h->pll.locked && grid_ok(h)))
        {
            enter_state(h, VSI_ST_WAIT_GRID);
        }
        else if (h->cmd.run)
        {
            h->contactor_close = true;
            enter_state(h, VSI_ST_CONNECTING);
        }
        break;

    case VSI_ST_CONNECTING:
        if (!h->cmd.run)
        {
            h->contactor_close = false;
            enter_state(h, VSI_ST_READY);
        }
        else if (h->state_cnt >= VSI_CONTACTOR_DELAY_CNT)
        {
            controllers_reset(h);                   /* bumpless: integrators = 0,     */
            h->pwm_enable = true;                   /* feed-forward gives v_inv = v_g */
            enter_state(h, VSI_ST_RUN);
        }
        break;

    case VSI_ST_RUN:
    {
        float p_cmd = clampf(h->cmd.p_ref_W,   -VSI_S_RATED, VSI_S_RATED);
        float q_cmd = clampf(h->cmd.q_ref_var, -VSI_S_RATED, VSI_S_RATED);
        h->p_ref = slew(h->p_ref, p_cmd, VSI_P_SLEW_W_PER_S   * VSI_TS);
        h->q_ref = slew(h->q_ref, q_cmd, VSI_Q_SLEW_VAR_PER_S * VSI_TS);
        current_control(h);
        if (!h->cmd.run) enter_state(h, VSI_ST_STOPPING);
        break;
    }

    case VSI_ST_STOPPING:
        h->p_ref = slew(h->p_ref, 0.0f, VSI_P_SLEW_W_PER_S   * VSI_TS);
        h->q_ref = slew(h->q_ref, 0.0f, VSI_Q_SLEW_VAR_PER_S * VSI_TS);
        current_control(h);
        if ((fabsf(h->p_ref) < VSI_STOP_PQ_THRESH) && (fabsf(h->q_ref) < VSI_STOP_PQ_THRESH))
        {
            h->pwm_enable = false;
            h->contactor_close = false;
            controllers_reset(h);
            enter_state(h, VSI_ST_READY);
        }
        break;

    case VSI_ST_FAULT:
    default:
        h->pwm_enable = false;
        h->contactor_close = false;
        if (h->cmd.fault_reset)
        {
            h->cmd.fault_reset = false;
            h->cmd.run = false;                     /* require a fresh run command */
            controllers_reset(h);
            if (h->fault_code & VSI_FLT_OFFSET_CAL)
            {
                for (int k = 0; k < 6; k++) h->acc[k] = 0.0f;   /* redo calibration */
                h->acc_n = 0U;
                h->fault_code = 0U;
                enter_state(h, VSI_ST_OFFSET_CAL);
            }
            else
            {
                h->fault_code = 0U;
                enter_state(h, VSI_ST_WAIT_GRID);
            }
        }
        break;
    }
}
