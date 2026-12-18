//! The gamma and Poisson distributions as R 4.5.3 computes them, milestone M42 (SoupX's S0; docs/PLAN.md
//! G3): `ebd0` (`src/nmath/bd0.c`, Morten Welinder's accurate deviance with its table), `dpois_raw`
//! (`dpois.c`), `dgamma` (`dgamma.c`), `pgamma` and its helpers (`pgamma.c`: `pgamma_smallx`,
//! `pd_upper_series`, `pd_lower_cf`, `pd_lower_series`, `dpnorm`, `ppois_asymp`, `pgamma_raw`), `ppois`
//! (`ppois.c`), and `qgamma` with `qchisq_appr` (`qgamma.c`). Each is translated statement by statement;
//! warnings have no effect on values and are dropped, NaN returns are kept. `log1pmx`, `lgamma1p`
//! (`pgamma.c`) and `stirlerr` are [`crate::nbinom`]'s.
//!
//! SoupX calls `ppois(lower.tail = FALSE)` (its non-expression test and `autoEstCont`'s `pp`),
//! `qgamma` (the estimates' intervals, `rhoHigh` and `rhoLow`) and `dgamma(x, shape, scale)` (the
//! posterior over the grid).

use crate::gamma::lgammafn;
use crate::libm::{exp, expm1, frexp, ldexp, log, log1p, pow};
use crate::nbinom::{lgamma1p, log1pmx, stirlerr};
use crate::normal::{dnorm, qnorm};
use crate::pnorm::pnorm;

const M_LN2: f64 = std::f64::consts::LN_2;
const M_2PI: f64 = 6.283185307179586476925286766559;
const M_SQRT_2PI: f64 = 2.50662827463100050241576528481104525301;
const X_LRG: f64 = 2.86111748575702815380240589208115399625e+307; // 2^1023 / pi

#[inline]
fn d0(log_p: bool) -> f64 {
    if log_p {
        f64::NEG_INFINITY
    } else {
        0.0
    }
}
#[inline]
fn d1(log_p: bool) -> f64 {
    if log_p {
        0.0
    } else {
        1.0
    }
}
#[inline]
fn dt0(lower_tail: bool, log_p: bool) -> f64 {
    if lower_tail {
        d0(log_p)
    } else {
        d1(log_p)
    }
}
#[inline]
fn dt1(lower_tail: bool, log_p: bool) -> f64 {
    if lower_tail {
        d1(log_p)
    } else {
        d0(log_p)
    }
}
#[inline]
fn d_exp(x: f64, log_p: bool) -> f64 {
    if log_p {
        x
    } else {
        exp(x)
    }
}
/// `R_Log1_Exp(x)`: log(1 - exp(x)).
#[inline]
pub fn log1_exp(x: f64) -> f64 {
    if x > -M_LN2 {
        log(-expm1(x))
    } else {
        log1p(-exp(x))
    }
}
/// R's `fmax2`.
#[inline]
fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if x < y {
        y
    } else {
        x
    }
}

/// `bd0_scale` (`bd0.c`): log(2048/1024), ..., log(1024/1024), each a sum of four `float`s (exact
/// in `f64`; generated from the C source's hexadecimal `float` literals).
#[rustfmt::skip]
const BD0_SCALE: [[f64; 4]; 129] = [
    [0.6931471824645996, -1.9046542121259336e-09, -8.78318373858934e-17, 3.061840738529369e-24],
    [0.6853040456771851, -4.2578264469739224e-08, -1.1723105396588968e-15, 6.20339263720161e-23],
    [0.6773988008499146, 2.274189014883632e-08, 1.4411920431605914e-15, 7.046384546650164e-23],
    [0.6699305772781372, -4.8293856025338755e-08, -8.664795531738382e-16, 7.049557660755325e-24],
    [0.6624060869216919, -4.791602492559832e-08, -2.161508226230938e-15, 7.092968360825275e-23],
    [0.6548244953155518, 6.237715233226027e-09, 1.1806699607549086e-16, 6.660323533535123e-25],
    [0.6471850872039795, -4.220866856030625e-08, -1.3817589176253094e-15, -1.1159932395766606e-23],
    [0.6400018930435181, -4.979170142860312e-08, 4.887013763907625e-16, 1.6847465694533583e-23],
    [0.6327667236328125, -5.406177194799966e-08, -2.7224545250006775e-15, -2.9070780223955397e-23],
    [0.6249561309814453, 3.285935434860221e-08, 1.201672936775467e-16, -8.668233185091897e-24],
    [0.6181373596191406, -6.406189467789147e-11, 3.550580962335878e-18, -3.623679406748965e-25],
    [0.6107416152954102, 4.229853800552519e-08, 1.548143293520366e-15, -5.446353118719766e-23],
    [0.6032907962799072, 5.515817491641428e-08, 2.1193636784238266e-15, 1.247109826410663e-22],
    [0.5963221788406372, 3.28135385530004e-09, -1.4033469816541837e-16, 5.544061982643074e-24],
    [0.5893045663833618, 4.307998580088679e-08, -3.2446651600595306e-15, -2.569782398567476e-23],
    [0.5822374820709229, -3.983067387025585e-08, 2.9387905513776885e-15, 1.6124430498687833e-22],
    [0.5751199722290039, 2.242384056216906e-09, -2.204516403537114e-17, 4.078543753751354e-25],
    [0.5685046911239624, 4.422870603093543e-08, 2.7879957109977287e-16, -9.741708794029408e-24],
    [0.5618454217910767, 2.147161382026752e-08, 1.3374919170106156e-15, -2.326922260336506e-23],
    [0.554580807685852, 4.57783499996367e-09, 2.633145912141026e-16, 2.070995903387998e-23],
    [0.5478278398513794, -7.667999568639061e-09, 6.199095327775322e-16, 6.341979011056023e-24],
    [0.5410289764404297, -3.7302321231891256e-08, -3.3801781496424835e-15, 1.4469198371142414e-22],
    [0.5347557067871094, 4.382891916066001e-08, -8.601820749692393e-16, -8.775950563978016e-24],
    [0.5278670787811279, 1.0839714903454478e-08, -4.480281248130319e-16, 3.8840996084516777e-23],
    [0.5215104818344116, 4.2031594205127476e-08, 1.211009992711288e-15, -2.3206744819671555e-23],
    [0.5145297050476074, -1.2322940889930578e-08, 2.820084495413274e-16, 1.880026562185923e-23],
    [0.5080875158309937, -1.2297126872340414e-08, -4.295835588700959e-16, -1.8036626177499945e-23],
    [0.5016034841537476, 5.9145378372704727e-08, 1.2728561033550608e-15, -5.824094430019416e-23],
    [0.4950772523880005, 1.4409851090135817e-08, -6.381910184083422e-17, -3.500509376717118e-25],
    [0.48910707235336304, 2.745798610703787e-08, -1.4470418644525664e-15, 4.211866896949939e-23],
    [0.4824984669685364, 1.762245460668055e-08, 4.128675224747099e-16, 2.6082691866392177e-23],
    [0.4764525294303894, -1.2470243504481004e-08, -9.162193924794196e-17, 3.765782542240376e-24],
    [0.469759464263916, -5.450353945946063e-09, -4.304846960468561e-16, 2.074710343707083e-25],
    [0.46363574266433716, -1.7013046527125653e-09, 7.601622738878589e-18, -2.0415879231895994e-25],
    [0.4574742913246155, 6.943684516258486e-10, -2.5461310777374286e-17, 5.5412533419976475e-25],
    [0.4512746334075928, 1.0731865174307131e-08, 6.374000219845047e-16, 3.901547318408994e-23],
    [0.44503629207611084, 2.8650656958006948e-08, -9.155352545558342e-16, -4.7365878254772817e-23],
    [0.43938833475112915, 2.6186132373595683e-08, 1.3619601577579505e-15, -5.2672794844240613e-23],
    [0.4330751895904541, 1.9065733880552216e-08, 1.014319201479946e-15, 1.0145670737413337e-22],
    [0.42735910415649414, -1.141359362577532e-08, 1.3242044582274781e-16, -1.0240055893684678e-23],
    [0.42096930742263794, -1.2778508917676845e-08, 6.143525731270704e-16, 1.419242178938019e-23],
    [0.4151833653450012, -7.767916088141646e-09, 5.955443124124071e-16, 2.732668133771502e-23],
    [0.4093637466430664, 1.8807551072086426e-09, 1.9153331349462894e-16, -5.6208063158075e-24],
    [0.40351009368896484, -2.0416603518924603e-08, -2.93405013148838e-16, 1.894346911970581e-24],
    [0.39762192964553833, 1.0016001361634608e-09, 2.2863242352463633e-17, 9.458133611770764e-25],
    [0.3916988968849182, 1.545909711353488e-08, 1.0962823446210085e-15, 3.108302239821126e-23],
    [0.3864043951034546, -2.076412375373593e-09, 1.5073464810114547e-16, 7.412449454375094e-24],
    [0.38041436672210693, -8.244395388601333e-09, 1.4866224964678982e-16, -3.927292740683968e-24],
    [0.3743882179260254, 9.158529934438775e-09, 5.656919067358501e-16, 3.4213474905617904e-23],
    [0.36900103092193604, -2.2253590969967263e-08, 6.231405399548338e-16, -2.1564751355837555e-23],
    [0.36358463764190674, -2.6778728567933285e-08, -9.943908455716573e-16, -4.704929732945495e-24],
    [0.35745590925216675, -2.033036139437172e-08, -1.5794492077344114e-15, 6.318678032068057e-23],
    [0.3519763946533203, 2.850385882879891e-08, -9.566434575519799e-16, -6.409595040255684e-24],
    [0.3464667797088623, -1.236265312343221e-08, -6.003368248279719e-16, -2.860901497105794e-24],
    [0.3409265875816345, -6.110413286464222e-10, 1.7467136243918857e-17, 1.9962587429804357e-25],
    [0.3353555202484131, 2.167272583619706e-08, -1.0918773497788125e-15, -3.047574780704126e-23],
    [0.33045530319213867, -1.608884048209802e-08, -3.833435008838916e-16, -7.683741875124221e-24],
    [0.3248254060745239, 2.801670362373443e-08, -2.0725720961098414e-16, 1.3160777896524739e-23],
    [0.3191636800765991, 2.6222629401218e-08, -1.3995222573204161e-15, 8.599883909680833e-23],
    [0.31418323516845703, 2.6826626253750874e-08, -9.792556373536439e-16, 2.2954960929108544e-23],
    [0.3084607720375061, 1.368350943664609e-08, 5.591995050742643e-16, -1.1938701403427125e-23],
    [0.3034266233444214, -8.629042369534545e-09, -5.222554219259392e-16, 3.228770766379237e-23],
    [0.2983669638633728, 8.688424202318856e-09, 2.764116793423446e-16, -1.0171858868428321e-23],
    [0.29255300760269165, -4.91631446664087e-09, 2.562284723960507e-16, -2.6341575505102177e-23],
    [0.28743791580200195, -1.3782395669181824e-08, 7.29039351877645e-16, -4.431977943282236e-24],
    [0.28229647874832153, 2.3770866164340987e-08, 6.449228392264254e-16, 3.417536976845211e-23],
    [0.27712851762771606, 1.4733029018998423e-08, 6.793364114448283e-16, 3.593898034032222e-24],
    [0.27193373441696167, -1.8933320689029642e-08, 7.77939410955583e-16, 2.591972424742619e-23],
    [0.2667117714881897, 1.4300387263244119e-11, -7.458876800955772e-19, 4.247418782257993e-26],
    [0.2622140049934387, 7.802219315067305e-09, 5.022431038767539e-16, -2.4063174816868367e-23],
    [0.25694090127944946, 2.9618050234603288e-08, 7.279528203645545e-16, 2.638556081145549e-23],
    [0.2516399025917053, -6.44787778725231e-09, 4.122028133693521e-16, 7.427559296153698e-24],
    [0.2470736801624298, -1.9981829524340355e-09, -1.0909757890855787e-16, 6.236552089808213e-24],
    [0.24171993136405945, 5.523085988556886e-09, -2.686547633696265e-16, -2.764495989170092e-24],
    [0.23710808157920837, 1.0085374313462125e-08, -4.775626813761317e-16, 2.330620598032363e-23],
    [0.231700599193573, -1.3946383603524737e-08, 1.0970921279709183e-17, 3.229909378627549e-25],
    [0.22704219818115234, -6.451284839670279e-09, -4.2529947798112047e-16, -1.0260254677162862e-23],
    [0.2223619818687439, 1.4110645096820917e-08, 6.025568981827254e-16, 1.9385180739531644e-23],
    [0.21765980124473572, -8.286782815503102e-09, 5.232363919579781e-16, 5.078443538654066e-23],
    [0.21214580535888672, -8.254218641923217e-09, 3.255553133321774e-16, 1.571430013634162e-23],
    [0.20739519596099854, -1.6149279691290985e-09, 2.1131592679643073e-17, 1.4275617427027514e-24],
    [0.20262190699577332, 8.597639933327628e-09, -3.3804619056798137e-16, 2.5623235609364303e-24],
    [0.19782572984695435, 1.348296585490516e-08, -3.2024568730231384e-16, -2.5712252251631252e-23],
    [0.1930064558982849, 9.956859781112826e-10, 9.001674563844606e-17, -3.754797654135173e-24],
    [0.1889725625514984, 4.2415360113068346e-09, 3.8086815297465933e-16, -2.1147402916208568e-23],
    [0.18411031365394592, 6.931054841174955e-09, -3.4784858522920016e-16, 2.4665943434547742e-23],
    [0.17922431230545044, 5.0739235035734964e-09, 3.2221329189922637e-16, -1.0379009008973928e-23],
    [0.17431432008743286, 3.794385250444066e-09, 3.190066898587176e-16, 2.0292714723890484e-23],
    [0.17020416259765625, 3.4223344158590407e-09, -1.8846416901959178e-16, 1.1415315069779235e-23],
    [0.16524958610534668, -1.3210039284672348e-08, -2.3213954359040806e-16, 3.043054213286757e-24],
    [0.1602703034877777, 6.007922159767531e-09, -7.521047737154288e-17, -1.2649106048711768e-25],
    [0.15610191226005554, -1.2301535790015805e-08, 3.0175617567361414e-16, -8.633806506327147e-24],
    [0.15191605687141418, -1.4845571882915465e-08, -3.265830289949929e-16, -1.5268151962784823e-23],
    [0.14686977863311768, -4.6748995785605985e-09, -4.294291341758996e-16, 1.328295982896899e-23],
    [0.142645001411438, 9.186472027522541e-09, -8.049373155998929e-16, 1.437998766909278e-23],
    [0.1384023129940033, 9.86511672351753e-09, -8.837306496940929e-16, 7.295324909194215e-24],
    [0.1332872211933136, 9.990350768873668e-10, 3.316946610734358e-17, 2.7351440526086287e-24],
    [0.129004567861557, -7.46120853989396e-09, -6.212113165383437e-16, 1.855187264989731e-24],
    [0.12470348179340363, -3.2924463155836747e-09, -7.404120132741752e-17, 1.3246955625609024e-24],
    [0.12038381397724152, 3.3791991427278845e-09, 1.6214981996371606e-16, -6.00070673940474e-24],
    [0.11604541540145874, 3.5638392237302696e-10, -7.354219635108878e-18, 7.794312440645008e-26],
    [0.11168810725212097, 3.136765958089427e-09, -8.994406293238225e-19, -7.920937558182207e-26],
    [0.10731174051761627, -4.728527791542092e-09, -4.2976339455270984e-16, 5.351143287258107e-24],
    [0.10291612148284912, 2.8332007850906393e-09, 4.925742757234052e-17, 2.794436810397303e-24],
    [0.09850110113620758, 4.970725164810119e-09, 4.130512756847049e-16, 6.313449560595865e-25],
    [0.09406651556491852, -6.525850970717784e-09, -1.3492816627243298e-16, -9.079650179574527e-24],
    [0.08961215615272522, 2.5369617517867482e-09, 1.6110664594961319e-16, -5.189504504486964e-24],
    [0.08603434264659882, -5.304795713811927e-09, 5.127575488441481e-17, 1.463615545692133e-24],
    [0.08154398202896118, 2.0112156384755053e-09, 8.065769331577608e-17, -3.0150319017810437e-24],
    [0.07703337073326111, 5.7495661565099e-09, -2.503851097302985e-16, -1.846143093040508e-23],
    [0.07250232994556427, 1.177662634077592e-09, -3.525476857925506e-17, 1.3164077898906505e-24],
    [0.0688626617193222, -7.043545302565235e-09, 2.49712406751501e-16, 1.0686882487619963e-23],
    [0.06429435312747955, -2.422082090447475e-09, -2.0555896149129847e-16, 8.602907613530545e-24],
    [0.0606246218085289, 7.905943261166115e-12, -8.270443345471096e-19, -2.3533820836754142e-26],
    [0.056018441915512085, -5.139745296034448e-10, -3.811651571366802e-17, 1.9072195442219776e-24],
    [0.052318163216114044, -3.5574325707443677e-09, 9.191155834145393e-17, -5.321463973420977e-24],
    [0.04767347127199173, -1.8026349302147082e-09, 1.0329634289704177e-16, -2.2283569301283993e-24],
    [0.04394212365150452, -1.795005699634089e-09, -5.3817402974104447e-17, -1.3996196977941442e-24],
    [0.040196798741817474, 3.8451930528538014e-10, -2.4485452721520977e-17, -7.386769024377949e-26],
    [0.0354953333735466, -3.5901653872016936e-10, -2.073207767866976e-17, -2.412097216555168e-26],
    [0.0317181795835495, 6.87235046648027e-10, -6.430478093749473e-18, 1.3508692031871337e-25],
    [0.02792670577764511, 7.568773385813188e-10, -4.22031585165944e-17, 2.534760563692782e-24],
    [0.02412080392241478, -1.1255707477175747e-09, 4.89700584100947e-17, 1.4172214525647275e-24],
    [0.01934296265244484, 1.9068610579431322e-10, -1.0635946218849709e-17, -5.300489542457734e-25],
    [0.015504186972975731, -4.3701048335620385e-10, 6.61106154763715e-18, 2.5398086818405174e-25],
    [0.01165061630308628, 9.168890091615367e-10, -1.5848697818454755e-17, -1.350491609984469e-24],
    [0.007782140746712685, -3.046577434773212e-10, 7.793435996762285e-18, 4.660100148208369e-25],
    [0.0038986406289041042, -2.1324678134426733e-10, 1.2541658163801307e-19, 8.745035431740123e-27],
    [0.0, 0.0, 0.0, 0.0],
];

/// `ebd0(x, M)`: `(yh, yl)` with `yh + yl = bd0(x, M) = M * D0(x/M)`, accurately (`bd0.c`).
pub fn ebd0(x: f64, m: f64) -> (f64, f64) {
    const SB: i32 = 10;
    const S: f64 = (1u32 << SB) as f64; // 1024
    const N: i32 = 128;
    let mut yl = 0.0;
    let mut yh = 0.0;
    if x == m {
        return (yh, yl);
    }
    if x == 0.0 {
        return (m, yl);
    }
    if m == 0.0 {
        return (f64::INFINITY, yl);
    }
    if m / x == f64::INFINITY {
        return (m, yl);
    }
    let (r, e) = frexp(m / x);
    // prevent later overflow
    if M_LN2 * (-(e as f64)) > 1.0 + f64::MAX / x {
        return (f64::INFINITY, yl);
    }
    let i = ((r - 0.5) * (2 * N) as f64 + 0.5).floor() as i32;
    let f = (S / (0.5 + i as f64 / (2.0 * N as f64)) + 0.5).floor();
    let fg = ldexp(f, -(e + SB));
    if fg == f64::INFINITY {
        return (fg, yl);
    }
    let add1 = |d: f64, yh: &mut f64, yl: &mut f64| {
        let d1 = (d + 0.5).floor();
        let d2 = d - d1;
        *yh += d1;
        *yl += d2;
    };
    add1(-x * log1pmx((m * fg - x) / x), &mut yh, &mut yl);
    if fg == 1.0 {
        return (yh, yl);
    }
    let i = i as usize;
    for j in 0..4 {
        add1(x * BD0_SCALE[i][j], &mut yh, &mut yl);
        add1(-x * BD0_SCALE[0][j] * e as f64, &mut yh, &mut yl);
        if !yh.is_finite() {
            return (f64::INFINITY, 0.0);
        }
    }
    add1(m, &mut yh, &mut yl);
    add1(-m * fg, &mut yh, &mut yl);
    (yh, yl)
}

/// `dpois_raw(x, lambda, give_log)` (`dpois.c`): the Poisson probability for any `x >= 0`.
pub fn dpois_raw(x: f64, lambda: f64, give_log: bool) -> f64 {
    if lambda == 0.0 {
        return if x == 0.0 { d1(give_log) } else { d0(give_log) };
    }
    if !lambda.is_finite() {
        return d0(give_log);
    }
    if x < 0.0 {
        return d0(give_log);
    }
    if x <= lambda * f64::MIN_POSITIVE {
        return d_exp(-lambda, give_log);
    }
    if lambda < x * f64::MIN_POSITIVE {
        if !x.is_finite() {
            return d0(give_log);
        }
        return d_exp(-lambda + x * log(lambda) - lgammafn(x + 1.0), give_log);
    }
    let (yh, mut yl) = ebd0(x, lambda);
    yl += stirlerr(x);
    let lrg_x = x >= X_LRG;
    let r = if lrg_x { M_SQRT_2PI * x.sqrt() } else { M_2PI * x };
    if give_log {
        -yl - yh - (if lrg_x { log(r) } else { 0.5 * log(r) })
    } else {
        exp(-yl) * exp(-yh) / (if lrg_x { r } else { r.sqrt() })
    }
}

/// `dgamma(x, shape, scale, give_log)` (`dgamma.c`).
pub fn dgamma(x: f64, shape: f64, scale: f64, give_log: bool) -> f64 {
    if x.is_nan() || shape.is_nan() || scale.is_nan() {
        return x + shape + scale;
    }
    if shape < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    if x < 0.0 {
        return d0(give_log);
    }
    if shape == 0.0 {
        return if x == 0.0 { f64::INFINITY } else { d0(give_log) };
    }
    if x == 0.0 {
        if shape < 1.0 {
            return f64::INFINITY;
        }
        if shape > 1.0 {
            return d0(give_log);
        }
        return if give_log { -log(scale) } else { 1.0 / scale };
    }
    if shape < 1.0 {
        let pr = dpois_raw(shape, x / scale, give_log);
        return if give_log {
            pr + if (shape / x).is_finite() { log(shape / x) } else { log(shape) - log(x) }
        } else {
            pr * shape / x
        };
    }
    let pr = dpois_raw(shape - 1.0, x / scale, give_log);
    if give_log {
        pr - log(scale)
    } else {
        pr / scale
    }
}

const SCALEFACTOR: f64 = 4294967296.0 * 4294967296.0 * 4294967296.0 * 4294967296.0 * 4294967296.0 * 4294967296.0 * 4294967296.0 * 4294967296.0;
/// `M_cutoff = M_LN2 * DBL_MAX_EXP / DBL_EPSILON`.
const M_CUTOFF: f64 = M_LN2 * (f64::MAX_EXP as f64) / f64::EPSILON;

fn dpois_wrap(x_plus_1: f64, lambda: f64, give_log: bool) -> f64 {
    if !lambda.is_finite() {
        return d0(give_log);
    }
    if x_plus_1 > 1.0 {
        return dpois_raw(x_plus_1 - 1.0, lambda, give_log);
    }
    if lambda > (x_plus_1 - 1.0).abs() * M_CUTOFF {
        d_exp(-lambda - lgammafn(x_plus_1), give_log)
    } else {
        let d = dpois_raw(x_plus_1, lambda, give_log);
        if give_log {
            d + log(x_plus_1 / lambda)
        } else {
            d * (x_plus_1 / lambda)
        }
    }
}

fn pgamma_smallx(x: f64, alph: f64, lower_tail: bool, log_p: bool) -> f64 {
    let mut sum = 0.0;
    let mut c = alph;
    let mut n = 0.0;
    loop {
        n += 1.0;
        c *= -x / n;
        let term = c / (alph + n);
        sum += term;
        if !(term.abs() > f64::EPSILON * sum.abs()) {
            break;
        }
    }
    if lower_tail {
        let f1 = if log_p { log1p(sum) } else { 1.0 + sum };
        let f2;
        if alph > 1.0 {
            let t = dpois_raw(alph, x, log_p);
            f2 = if log_p { t + x } else { t * exp(x) };
        } else if log_p {
            f2 = alph * log(x) - lgamma1p(alph);
        } else {
            f2 = pow(x, alph) / exp(lgamma1p(alph));
        }
        if log_p {
            f1 + f2
        } else {
            f1 * f2
        }
    } else {
        let lf2 = alph * log(x) - lgamma1p(alph);
        if log_p {
            log1_exp(log1p(sum) + lf2)
        } else {
            let f1m1 = sum;
            let f2m1 = expm1(lf2);
            -(f1m1 + f2m1 + f1m1 * f2m1)
        }
    }
}

fn pd_upper_series(x: f64, mut y: f64, log_p: bool) -> f64 {
    let mut term = x / y;
    let mut sum = term;
    loop {
        y += 1.0;
        term *= x / y;
        sum += term;
        if !(term > sum * f64::EPSILON) {
            break;
        }
    }
    if log_p {
        log(sum)
    } else {
        sum
    }
}

fn pd_lower_cf(y: f64, d: f64) -> f64 {
    let mut f = 0.0;
    const MAX_IT: f64 = 200000.0;
    if y == 0.0 {
        return 0.0;
    }
    let mut f0 = y / d;
    if (y - 1.0).abs() < d.abs() * f64::EPSILON {
        return f0;
    }
    if f0 > 1.0 {
        f0 = 1.0;
    }
    let mut c2 = y;
    let mut c4 = d;
    let mut a1 = 0.0;
    let mut b1 = 1.0;
    let mut a2 = y;
    let mut b2 = d;
    while b2 > SCALEFACTOR {
        a1 /= SCALEFACTOR;
        b1 /= SCALEFACTOR;
        a2 /= SCALEFACTOR;
        b2 /= SCALEFACTOR;
    }
    let mut i = 0.0;
    let mut of = -1.0;
    while i < MAX_IT {
        i += 1.0;
        c2 -= 1.0;
        let mut c3 = i * c2;
        c4 += 2.0;
        a1 = c4 * a2 + c3 * a1;
        b1 = c4 * b2 + c3 * b1;

        i += 1.0;
        c2 -= 1.0;
        c3 = i * c2;
        c4 += 2.0;
        a2 = c4 * a1 + c3 * a2;
        b2 = c4 * b1 + c3 * b2;

        if b2 > SCALEFACTOR {
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        }
        if b2 != 0.0 {
            f = a2 / b2;
            if (f - of).abs() <= f64::EPSILON * fmax2(f0, f.abs()) {
                return f;
            }
            of = f;
        }
    }
    f // NON-convergence warning in R
}

fn pd_lower_series(lambda: f64, mut y: f64) -> f64 {
    let mut term = 1.0;
    let mut sum = 0.0;
    while y >= 1.0 && term > sum * f64::EPSILON {
        term *= y / lambda;
        sum += term;
        y -= 1.0;
    }
    if y != y.floor() {
        let f = pd_lower_cf(y, lambda + 1.0 - y);
        sum += term * f;
    }
    sum
}

fn dpnorm(mut x: f64, mut lower_tail: bool, lp: f64) -> f64 {
    if x < 0.0 {
        x = -x;
        lower_tail = !lower_tail;
    }
    if x > 10.0 && !lower_tail {
        let mut term = 1.0 / x;
        let mut sum = term;
        let x2 = x * x;
        let mut i = 1.0;
        loop {
            term *= -i / x2;
            sum += term;
            i += 2.0;
            if !(term.abs() > f64::EPSILON * sum) {
                break;
            }
        }
        1.0 / sum
    } else {
        let d = dnorm(x, 0.0, 1.0, false);
        d / exp(lp)
    }
}

fn ppois_asymp(x: f64, lambda: f64, lower_tail: bool, log_p: bool) -> f64 {
    const COEFS_A: [f64; 8] = [
        -1e99,
        2.0 / 3.0,
        -4.0 / 135.0,
        8.0 / 2835.0,
        16.0 / 8505.0,
        -8992.0 / 12629925.0,
        -334144.0 / 492567075.0,
        698752.0 / 1477701225.0,
    ];
    const COEFS_B: [f64; 8] = [
        -1e99,
        1.0 / 12.0,
        1.0 / 288.0,
        -139.0 / 51840.0,
        -571.0 / 2488320.0,
        163879.0 / 209018880.0,
        5246819.0 / 75246796800.0,
        -534703531.0 / 902961561600.0,
    ];
    let dfm = lambda - x;
    let pt_ = -log1pmx(dfm / x);
    let mut s2pt = (2.0 * x * pt_).sqrt();
    if dfm < 0.0 {
        s2pt = -s2pt;
    }
    let mut res12 = 0.0;
    let mut res1_term = x.sqrt();
    let mut res1_ig = res1_term;
    let mut res2_term = s2pt;
    let mut res2_ig = res2_term;
    for i in 1..8 {
        res12 += res1_ig * COEFS_A[i];
        res12 += res2_ig * COEFS_B[i];
        res1_term *= pt_ / i as f64;
        res2_term *= 2.0 * pt_ / (2 * i + 1) as f64;
        res1_ig = res1_ig / x + res1_term;
        res2_ig = res2_ig / x + res2_term;
    }
    let mut elfb = x;
    let mut elfb_term = 1.0;
    for i in 1..8 {
        elfb += elfb_term * COEFS_B[i];
        elfb_term /= x;
    }
    if !lower_tail {
        elfb = -elfb;
    }
    let f = res12 / elfb;
    let np = pnorm(s2pt, 0.0, 1.0, !lower_tail, log_p);
    if log_p {
        let n_d_over_p = dpnorm(s2pt, !lower_tail, np);
        np + log1p(f * n_d_over_p)
    } else {
        let nd = dnorm(s2pt, 0.0, 1.0, log_p);
        np + f * nd
    }
}

/// `pgamma_raw(x, alph, lower_tail, log_p)` (`pgamma.c`), for `alph > 0` and not NA.
pub fn pgamma_raw(x: f64, alph: f64, lower_tail: bool, log_p: bool) -> f64 {
    // R_P_bounds_01(x, 0., ML_POSINF)
    if x <= 0.0 {
        return dt0(lower_tail, log_p);
    }
    if x >= f64::INFINITY {
        return dt1(lower_tail, log_p);
    }
    let res;
    if x < 1.0 {
        res = pgamma_smallx(x, alph, lower_tail, log_p);
    } else if x <= alph - 1.0 && x < 0.8 * (alph + 50.0) {
        let sum = pd_upper_series(x, alph, log_p);
        let d = dpois_wrap(alph, x, log_p);
        res = if !lower_tail {
            if log_p {
                log1_exp(d + sum)
            } else {
                1.0 - d * sum
            }
        } else if log_p {
            sum + d
        } else {
            sum * d
        };
    } else if alph - 1.0 < x && alph < 0.8 * (x + 50.0) {
        let sum;
        let d = dpois_wrap(alph, x, log_p);
        if alph < 1.0 {
            if x * f64::EPSILON > 1.0 - alph {
                sum = d1(log_p);
            } else {
                let f = pd_lower_cf(alph, x - (alph - 1.0)) * x / alph;
                sum = if log_p { log(f) } else { f };
            }
        } else {
            let s = pd_lower_series(x, alph - 1.0);
            sum = if log_p { log1p(s) } else { 1.0 + s };
        }
        res = if !lower_tail {
            if log_p {
                sum + d
            } else {
                sum * d
            }
        } else if log_p {
            log1_exp(d + sum)
        } else {
            1.0 - d * sum
        };
    } else {
        res = ppois_asymp(alph - 1.0, x, !lower_tail, log_p);
    }
    if !log_p && res < f64::MIN_POSITIVE / f64::EPSILON {
        exp(pgamma_raw(x, alph, lower_tail, true))
    } else {
        res
    }
}

/// `pgamma(x, alph, scale, lower_tail, log_p)` (`pgamma.c`).
pub fn pgamma(mut x: f64, alph: f64, scale: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || alph.is_nan() || scale.is_nan() {
        return x + alph + scale;
    }
    if alph < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    x /= scale;
    if x.is_nan() {
        return x;
    }
    if alph == 0.0 {
        return if x <= 0.0 { dt0(lower_tail, log_p) } else { dt1(lower_tail, log_p) };
    }
    pgamma_raw(x, alph, lower_tail, log_p)
}

/// `ppois(x, lambda, lower_tail, log_p)` (`ppois.c`).
pub fn ppois(mut x: f64, lambda: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x.is_nan() || lambda.is_nan() {
        return x + lambda;
    }
    if lambda < 0.0 {
        return f64::NAN;
    }
    if x < 0.0 {
        return dt0(lower_tail, log_p);
    }
    if lambda == 0.0 {
        return dt1(lower_tail, log_p);
    }
    if !x.is_finite() {
        return dt1(lower_tail, log_p);
    }
    x = (x + 1e-7).floor();
    pgamma(lambda, x + 1.0, 1.0, !lower_tail, log_p)
}

/// `R_DT_log(p)` and `R_DT_Clog(p)` (`dpq.h`).
fn dt_log(p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if lower_tail {
        if log_p {
            p
        } else {
            log(p)
        }
    } else if log_p {
        log1_exp(p)
    } else {
        log1p(-p)
    }
}
fn dt_clog(p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if lower_tail {
        if log_p {
            log1_exp(p)
        } else {
            log1p(-p)
        }
    } else if log_p {
        p
    } else {
        log(p)
    }
}

/// `qchisq_appr(p, nu, g, lower_tail, log_p, tol)` (`qgamma.c`): the starting approximation.
pub fn qchisq_appr(p: f64, nu: f64, g: f64, lower_tail: bool, log_p: bool, tol: f64) -> f64 {
    const C7: f64 = 4.67;
    const C8: f64 = 6.66;
    const C9: f64 = 6.73;
    const C10: f64 = 13.32;
    if p.is_nan() || nu.is_nan() {
        return p + nu;
    }
    if (log_p && p > 0.0) || (!log_p && (p < 0.0 || p > 1.0)) {
        return f64::NAN;
    }
    if nu <= 0.0 {
        return f64::NAN;
    }
    let alpha = 0.5 * nu;
    let c = alpha - 1.0;
    let mut ch;
    let p1 = dt_log(p, lower_tail, log_p);
    if nu < (-1.24) * p1 {
        let lgam1pa = if alpha < 0.5 { lgamma1p(alpha) } else { log(alpha) + g };
        ch = exp((lgam1pa + p1) / alpha + M_LN2);
    } else if nu > 0.32 {
        let x = qnorm(p, 0.0, 1.0, lower_tail, log_p);
        let p1 = 2.0 / (9.0 * nu);
        ch = nu * pow(x * p1.sqrt() + 1.0 - p1, 3.0);
        if ch > 2.2 * nu + 6.0 {
            ch = -2.0 * (dt_clog(p, lower_tail, log_p) - c * log(0.5 * ch) + g);
        }
    } else {
        ch = 0.4;
        let a = dt_clog(p, lower_tail, log_p) + g + c * M_LN2;
        loop {
            let q = ch;
            let p1 = 1.0 / (1.0 + ch * (C7 + ch));
            let p2 = ch * (C9 + ch * (C8 + ch));
            let t = -0.5 + (C7 + 2.0 * ch) * p1 - (C9 + ch * (C10 + 3.0 * ch)) / p2;
            ch -= (1.0 - exp(a + 0.5 * ch) * p2 * p1) / t;
            if !((q - ch).abs() > tol * ch.abs()) {
                break;
            }
        }
    }
    ch
}

/// `qgamma(p, alpha, scale, lower_tail, log_p)` (`qgamma.c`): AS 91 with R's final Newton steps.
pub fn qgamma(mut p: f64, alpha: f64, scale: f64, lower_tail: bool, mut log_p: bool) -> f64 {
    const EPS1: f64 = 1e-2;
    const EPS2: f64 = 5e-7;
    const EPS_N: f64 = 1e-15;
    const MAXIT: i32 = 1000;
    const P_MIN: f64 = 1e-100;
    const P_MAX: f64 = 1.0 - 1e-14;
    let i420 = 1.0 / 420.0;
    let i2520 = 1.0 / 2520.0;
    let i5040 = 1.0 / 5040.0;

    if p.is_nan() || alpha.is_nan() || scale.is_nan() {
        return p + alpha + scale;
    }
    // R_Q_P01_boundaries(p, 0., ML_POSINF)
    if log_p {
        if p > 0.0 {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lower_tail { f64::INFINITY } else { 0.0 };
        }
        if p == f64::NEG_INFINITY {
            return if lower_tail { 0.0 } else { f64::INFINITY };
        }
    } else {
        if p < 0.0 || p > 1.0 {
            return f64::NAN;
        }
        if p == 0.0 {
            return if lower_tail { 0.0 } else { f64::INFINITY };
        }
        if p == 1.0 {
            return if lower_tail { f64::INFINITY } else { 0.0 };
        }
    }
    if alpha < 0.0 || scale <= 0.0 {
        return f64::NAN;
    }
    if alpha == 0.0 {
        return 0.0;
    }
    let mut max_it_newton = 1;
    if alpha < 1e-10 {
        max_it_newton = 7;
    }
    // R_DT_qIv(p)
    let mut p_ = if log_p {
        if lower_tail {
            exp(p)
        } else {
            -expm1(p)
        }
    } else if lower_tail {
        p
    } else {
        0.5 - p + 0.5
    };
    let mut g = lgammafn(alpha);

    // Phase I
    let mut ch = qchisq_appr(p, 2.0 * alpha, g, lower_tail, log_p, EPS1);
    'end: {
        if !ch.is_finite() {
            max_it_newton = 0;
            break 'end;
        }
        if ch < EPS2 {
            max_it_newton = 20;
            break 'end;
        }
        if p_ > P_MAX || p_ < P_MIN {
            max_it_newton = 20;
            break 'end;
        }
        // Phase II
        let c = alpha - 1.0;
        let s6 = (120.0 + c * (346.0 + 127.0 * c)) * i5040;
        let ch0 = ch;
        for _ in 1..=MAXIT {
            let q = ch;
            let p1 = 0.5 * ch;
            let p2 = p_ - pgamma_raw(p1, alpha, true, false);
            if !p2.is_finite() || ch <= 0.0 {
                ch = ch0;
                max_it_newton = 27;
                break 'end;
            }
            let t = p2 * exp(alpha * M_LN2 + g + p1 - c * log(ch));
            let b = t / ch;
            let a = 0.5 * t - b * c;
            let s1 = (210.0 + a * (140.0 + a * (105.0 + a * (84.0 + a * (70.0 + 60.0 * a))))) * i420;
            let s2 = (420.0 + a * (735.0 + a * (966.0 + a * (1141.0 + 1278.0 * a)))) * i2520;
            let s3 = (210.0 + a * (462.0 + a * (707.0 + 932.0 * a))) * i2520;
            let s4 = (252.0 + a * (672.0 + 1182.0 * a) + c * (294.0 + a * (889.0 + 1740.0 * a))) * i5040;
            let s5 = (84.0 + 2264.0 * a + c * (1175.0 + 606.0 * a)) * i2520;
            ch += t * (1.0 + 0.5 * t * s1 - b * c * (s1 - b * (s2 - b * (s3 - b * (s4 - b * (s5 - b * s6))))));
            if (q - ch).abs() < EPS2 * ch {
                break 'end;
            }
            if (q - ch).abs() > 0.1 * ch {
                if ch < q {
                    ch = 0.9 * q;
                } else {
                    ch = 1.1 * q;
                }
            }
        }
        // no convergence in MAXIT iterations (R warns only under DEBUG_q)
    }
    // END:
    let mut x = 0.5 * scale * ch;
    if max_it_newton > 0 {
        if !log_p {
            p = log(p);
            log_p = true;
        }
        if x == 0.0 {
            let one_p = 1.0 + 1e-7;
            let one_m = 1.0 - 1e-7;
            x = f64::MIN_POSITIVE;
            p_ = pgamma(x, alpha, scale, lower_tail, log_p);
            if (lower_tail && p_ > p * one_p) || (!lower_tail && p_ < p * one_m) {
                return 0.0;
            }
        } else {
            p_ = pgamma(x, alpha, scale, lower_tail, log_p);
        }
        if p_ == f64::NEG_INFINITY {
            return 0.0;
        }
        for i in 1..=max_it_newton {
            let p1 = p_ - p;
            if p1.abs() < (EPS_N * p).abs() {
                break;
            }
            g = dgamma(x, alpha, scale, log_p);
            if g == d0(log_p) {
                break;
            }
            let mut t = if log_p { p1 * exp(p_ - g) } else { p1 / g };
            t = if lower_tail { x - t } else { x + t };
            p_ = pgamma(t, alpha, scale, lower_tail, log_p);
            if (p_ - p).abs() > p1.abs() || (i > 1 && (p_ - p).abs() == p1.abs()) {
                break;
            }
            x = t;
        }
    }
    x
}
