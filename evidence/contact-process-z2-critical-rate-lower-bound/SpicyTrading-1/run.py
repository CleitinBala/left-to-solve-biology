"""Certified enclosure for contact-process-z2-critical-rate-lower-bound
(https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound).

WHAT IS CERTIFIED.  The contact process on Z^2: an infected site recovers at rate 1, a healthy site
becomes infected at rate lambda times its number of infected nearest neighbours.  This program checks,
in exact integer arithmetic, a certificate that at lambda* = P/Q every invariant measure that is also
invariant under the symmetries of the lattice has infection density 0.  The upper invariant measure
has those symmetries, so it is the point mass on the all-healthy state at lambda*.  By the
self-duality of the contact process its density equals the probability that the process started from
a single infected site survives (Liggett, Interacting Particle Systems, 1985, Chapter VI), so the
process dies out at lambda*, hence lambda_c(Z^2) >= lambda*.
The upper endpoint 2 of the printed interval is NOT computed here: the contact process on Z^2
dominates the one on the line Z x {0}, so lambda_c(Z^2) <= lambda_c(Z), and lambda_c(Z) <= 2 is the
theorem of Holley and Liggett (Ann. Probab. 6 (1978) 198-206; Liggett, 1985, Chapter VI).  Sharper
upper bounds exist; none is needed here.

THE ARGUMENT.  Let mu be a probability measure on {0,1}^(Z^2), invariant for the process at rate
lambda* and invariant under translations and under the 8 rotations/reflections of the lattice.  For a
finite set A of sites write
        u[A] = mu(at least one site of A is infected),        u[empty set] = 0,
and rho = u[single site], the density.  By the symmetries u[A] depends only on the class of A modulo
these maps (function `canon` below).

(1) Stationarity.  For a finite non-empty set B let h_B(eta) = 1 if the configuration eta has an
    infected site in B, and 0 otherwise.  A recovery at x changes h_B (from 1 to 0) exactly when x is
    the only infected site of B.  An infection at x changes h_B (from 0 to 1) exactly when x is in B
    and B is entirely healthy; it has rate lambda times the number of infected neighbours of x, and
    those neighbours are then outside B.  So the generator gives
        L h_B = - sum_{x in B} 1[x is the only infected site of B]
                + lambda * sum_{x in B} sum_{y ~ x, y not in B} 1[B entirely healthy, y infected]
    (y ~ x: the four neighbours of x), and  int L h_B dmu = 0.  Since
        mu(x is the only infected site of B) = u[B] - u[B - x],
        mu(B entirely healthy, y infected)   = u[B + y] - u[B],
    this reads, multiplied by Q:
        H_B := Q sum_{x in B} ( u[B - x] - u[B] ) + P sum_{x in B} sum_{y ~ x, y not in B} ( u[B + y] - u[B] ) = 0.
(2) Positivity.  For disjoint finite sets A and T with T non-empty,
        g_{A,T} := mu(every site of A is healthy and every site of T is infected)
                 = sum over R subset of T of (-1)^(|R|+1) u[A + R]   >=  0
    (inclusion-exclusion over the sites of T: mu(A + R entirely healthy) = 1 - u[A + R], and the
    constants cancel because T is non-empty; the term with A + R empty is u[empty set] = 0).
(3) Size.  0 <= u[A] <= |A| rho  (u[A] is at most the sum over the sites x of A of mu(x infected), and
    each of these equals rho by translation invariance).
(4) The certificate consists of integers f_B for some non-empty sets B inside the set S, and integers
    a_k > 0 for some pairs (A_k, T_k) as in (2).  The program expands the linear form
        s := sum_B f_B H_B + sum_k a_k g_{A_k,T_k}  =  sum over classes c of s_c u[c]
    exactly, and checks that
        Gamma := s_{single site} + sum over the other classes c with s_c > 0 of s_c |c|   <   0
    (|c|: the number of sites of the sets in the class c).  Then, for mu:  s >= 0, because the first
    sum is 0 by (1) and every term of the second is >= 0 by (2);  and  s <= Gamma rho, because the
    single-site class contributes s_single rho exactly and, by (3), s_c u[c] <= s_c |c| rho when
    s_c > 0 and s_c u[c] <= 0 when s_c <= 0.  So Gamma rho >= 0 with Gamma < 0 and rho >= 0, i.e.
    rho = mu(a given site is infected) = 0.

The program verifies exactly, with Python integers: the format of the data, a_k > 0 for every k, and
Gamma < 0.  Nothing here is floating point.  Every check is an explicit test that stops the program
with a non-zero exit status (no `assert`, so `python -O` changes nothing).  The certificate was found
with a floating-point LP solver and rounded to integers; how it was found does not matter for the
check, and the rounding errors are part of s and therefore accounted for in Gamma.

WHAT MUST BE TRUSTED.  This file is a fixed program text plus the data assignments of P, Q, S, EXTRA,
A_UNIT, F_DATA and G_DATA, whose values must be plain literals: integers, lists of pairs of integers,
and strings.  The program cannot protect itself against a copy whose program text has been altered; a
reader should check that nothing but those literals differs from the published text.

CONVENTIONS OF THE DATA.  A subset of S is given by a mask: bit i of the mask <-> S[i].  Window j is the
list S + [EXTRA[j]]; a subset of a window is given by a mask over that list.  The masks are stored as
differences, to keep the file small:
  F_DATA = d_1, f_1, d_2, f_2, ...        the sets B have masks d_1, d_1 + d_2, ... (every d > 0), with
                                          their integers f_B;
  G_DATA = a sequence of groups  j, maskT, n, e_1, b_1, ..., e_n, b_n :  window j, the set T, and n sets A
                                          with masks e_1, e_1 + e_2, ... (every e >= 0); the integer
                                          a_k of the pair (A, T) is A_UNIT * b_k, with b_k > 0.
The integer lists are stored as zlib-compressed, base-85 text.  Running this file with the argument
--dump prints the decoded certificate (the sets B with f_B, and the quadruples window, maskA, maskT, a)
as JSON; the dump only decodes: it checks the format of the two lists, not the certificate, and it
prints no interval."""
import json, sys, zlib, base64
from fractions import Fraction

P, Q = 3890, 10000                      # lambda* = P/Q
S = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 0), (1, 1), (1, 2), (1, 3), (2, 0), (2, 1), (2, 2), (2, 3)]
EXTRA = [(-1, 0), (-1, 1), (0, -1), (1, -1)]                         # window j is S + [EXTRA[j]]
A_UNIT = 2048                        # a_k = A_UNIT * (stored integer)

F_DATA = (
    "c-l>wTaGI^3`4h)4K!fO@BMFV4#~Q}%zWJHq+-hwMNxA9^*ZyOU;WN_?R6ghR-"
    "Ja1p8A@rZ=S}exu+iXXyg9oZ}j$F`;A|<Hf#R+@2;_)9{xr@m!I*}+gfk=@$Sw0`gXUs4o~l_wL1^<v{rhkH|F)*r%vhZ-tL}FPxJP5{c@kHyw"
    "F?K_HXkv9!AN!v$_t00er?o@z7;>@3s6eTc4YMFz&r~OXu8sRo9w2O!xk)#<dSdJI|)z0{MV1_dT`r5l-3N@2^^?J-"
    "yY>*fy`9!z#R_MXJ9kd;aFxZ4Euu9CHr6S=avftA6@A-t_h5Lw17V@6K#>*}bvwB|r{OYkfT(rOw)~epkN7%&gJbb9&FwM|t-"
    "(iy+y$Jrb8b&TU$6E8dT=X6bbwpRzW=xtH&+K0W<jgJic+<#UX>9CiG*T)OeiIlrZ~T7NwOKd*VOy&K!<>EQ;4yr1{>kXtu+z~zeY+0PG~@aZe"
    "Xg4cLDRc{^xW3M+9gg0vM@jGle@8>OcoZl}Sao1wFU@U`ca^fe)pSx=NyIcD<`x}R2nwG8V1~DON7gXp>MEiPuEcHX5fO+|px9#b305yZD^Q$d"
    "qmyV_l@tB;32>|c<8264>J~XKIp^MNrj>EodetV4bd}fv$vT1FCqK{@Dam)gW?>Y_f@$@IPeR7UQI_WD?FZk*#9-wzjGxo5x8}R$~@g>-"
    "9S(9|^t1Ir<vV0U`b{)S4+@ANvTz!Mblc}{9r_uxQe1R2gaJ=@p$tBY3T<<Z)?RL%|`8LZao%}mnU@FKsd;*rUuaRCdo~YZ0`2Ey2lv)KrWJ*8"
    "IRG7=ZuA1fSfe1n|VjtT=oc6GPfWum0tNyAd>&L!Eh5%u=kR)~D1P-WA;HKmFj=A#6In6(+gI|U-daXOmNE|MBti%u=45|)kW-swYg<zn@Gn23"
    "#Msqybi?lGVz=I7LV9++gmdCCjJoe?_-"
    "w}r5zXa;uC;qDkwb%gY*098)VRwOvVFyB=?*_xK8#;Z%wesYEeEbQeWSaX(+v@{7!nSvqec6p;wPw;+xSIe6M&djONr^0~hX-"
    "943M|=aBy2qW=5SWjp3CWW2aGh$7H1n%V?zIO!p0t->o&Iaui#ZL2xpNWdS|;X75Tm$D5&N-qpPSv*%M#b-!*Tjgdgjhw}rP-"
    "&iMr3_KbubX!zWESHIo3c!kiriI>%{ssj(VOh@3NJDe;sPP{hX39>1N-"
    "}zrla#5FjwyL#5b^X}aloc4m3;;d!FAZA2M`k#j_{JtLanp9C)UL^pVFDSOw+yC!z?maFsjJIgYG2HYz#Jc=-"
    "|T^htpoUbnyXd9znD|;ccM4vvx!ifyg;Te^S}gfH~e+Wp1N-"
    "*B2Yl{nd@K1^Yh_)L;?&W4sk%v>E#1bj#(c5c0gfm6Z2~$v1s$&E#UwSuVFZ_N1)dgAbmngbh9tXmQ2#SA(gkyr#NT?89*h;fz9SVSUvVofBMX"
    "?K1zT$cVx@jS&*u*U6A02X^$a@qA)njHA|6)0nkN?%^>!so`Kjs>q|uQp9GSjyN5)XLonB|&Ajv^SrBnl%PoG!muonsi;6Anz@JmJ#Y-"
    "EtV{8MfnH+-lzP#8DJvNSDvAuE)*$|7YZF*^1QIVu&H3CZR)A=u|L#4c_ij_e~_B4A7^W#4X#)?jWM;*R(XX4q(@^)<{kpSU3-"
    "YQv8O1SGY)s@Oau~LMZYaVa9;z1$px;&|5`A2O=D=bx0IlFJeYqXY9-"
    "UTYhm2w^8AjOnY>?MYcKPm5)&8#a8^)qyqjDW*isNx>i0|cXDZaJ#7#g55aPIlt!%?kILjuD{!1dN2tS&zev0z}iEQiT$%r%Y|rWewacdtQujr"
    "juTB+JgBtvk~<jCt%=xUy*~!_xbRqa~_c7+ylJ+8&BUjdPIRxvrg({jT9qr5gOa`Qz8{+xzf_uN}JKvv*)3Y>%$XO6AQe!tlTMT!_m1Glt2kB2"
    "xAU>zq&bxMxYxU;5^l}qiCHJu;Y0lC^VMyZk%#d5#V8XF=ld;Lz!W~;R)eNJcSU@Va+WNN#5eT;WmkKRW=^N>{dK96vr+HFWpdJZ*;C4jA9R`?"
    "&Ed~N&fEF^fa5(iQD#xsoqXCaOC9YkTYUL@+2}9Yy=t=q8M<1S~WEJG`>;5*N7h~tj-B~w)-"
    "6RQLe^vyTJm6kd*Q*KMRLo_lG(5wsVlW!9I?#98^nFW#6KbB7FLA={miY<uILK4l(F6eJT~&9z_M>U-"
    "$;dx06a&UYmSgUXli~nWXVoq78jLF9722exZ_aT&hU-&uqBe#6>x2Bh`lrH~ybsS0!&HiD6Z5OB=J3@@&_Pd`iiTmTUck-SXMMym}$;k6?YVzg"
    "fF1;#wxfx1WV8Crj^4Ww<Rei(UiYZuN9^jjF#zPEI``e$vZGvB{-"
    "yo5P6Uj+RB{Mu9b9QB4sg`$bEW89N&ORGOo;Tvriv4kt1vRgmA@^eL4y@Kc=utE2*jC4_u<7HMVBDgfOcOl7C}nAVb<DAEUy?r<mGbH~Py=Zk="
    "*l12-qUJ;OJe86K@LpCebm+mm1lo=WcrlxQHpi#3OowE03Q;R66bi<!^E`6vhs?U(-"
    "eU))1nq{T&E>%7)3zG{qWg88s*HT>JsrjNFBo+0|Y!Mc;LZ4DZG(;?)RBbXRk{x4~*QfLi&sb0#@x|)-"
    "F_9Bv?4F*f)RI<GT}qFvU1<ktyVG(BknY;0I}IKx*>mCNfZn((4^JZ3BZ}2tCdzM{ONM3#As|xq`edhNLi3(S4o|JVN$ag|bTXDpH-jWsk|V-"
    "Q=a5Kouwjnrf?`tpe%_!P?WzOh*p8rM=kHe>s>eFA#L8u-"
    "^g_)MTX^4%4BrelDd$_CA`4cgwY)>6J}Kt_R;d%iu4LaF1Csc<_ljP5s?h11T9SdBxN<UeWV#Nal*`OOA#fUF{ICK*3}2UUN};C-"
    "P}T_TQ+&SMzsvmcry-"
    "m3kQ$+B5r6#Q&37`yfm>zIQcSdB#$f+?dXmf$qJwqkinGv73~c~U^F)ZY?MqFAM8#xSdsENn*MWRB6QU+kA|W;Y+MYHpO6G>TfJ#Pu=Xqj8>_3"
    "+Gp`Iomni%ogwc}6p3W<F_#`E}yv(L;3zR?Zp|I>>rSz8(40ldrv5I!rox|$)#NOk7lAde)yA1x(}h@bR%5_D#m)TMvRfSnbETWB>GgS4zTD@-"
    "RuWEhdb%G*dwj~!3HDcpN_kcd9X2;_xe!PZTZ@I{1q`v#)}?ZO(OB!g?8ud}JIFn@ArZtHOJ&QgkC`dC{TyY;%M0&JRmQBw{VEsK{0^lm8IGc_"
    "VGzNu=e1Qm&+Z~6M$JoGgZ8~V7B)~-BE{Tr#Dprb-"
    "N3=DJ#hP=ZgvotSe8nSsLrFtY48qg6~$L$o0wah23Owe>CTAuj#2>;ovOrDKFgl;S7S?Lo;_asweRJj6n*<YVF(+aBP$<T@srTO6@(bF8XPjCD"
    "i%0Om(u+?3q$sw&y|AvK;qcKNSVa6x^ULdrKQThS}OyqWj9Wtk&xo-"
    "w~OTvI1cNEmOG=DGM=^tF^LJDyEu>{dz#L!1%4EP3i*v<_O#FWw;tEA@*;2n6}v@36=9RfvTSUGHa08(Bl3$Oco$ztg&&&-"
    "$SIS|swaFSV{ll7LR_-0+Y0C(%lfKq?rlCHsV#-"
    "QbBHz`%K4i)K%EO!Q_O*JanO8lm^A{iQCL>rwM1d>ZNgV>y~h2kLquQM_`LxU}?dgN8b@avP6S=;>x1Cv-lx7c4MExcq24;HP+nx}%;HB~vkBt"
    "L03-ZZbmI!H?C3$jJpL`^1MwK8MGkt)0JSVm6A8K=T&849wdTgoB1;FjyFlPcO4DEiy)GKkq3-"
    "GfGJa71LLpF8uLKV(V8iyPUKOB!MLhTl(aPv|}FjW<Za>%}qXq{*cuWoW_nMj(2?m4fWw-WSZI2Yc5d&uYSsqb5fnw4i6H9>fzP?KYe@qV`^Tz"
    "N<;%b>if1hRL-V{qIXzuRn5EfN3MeP~$QG@Nb$nXg*(VJ^D-6RbgMX@m+TxP^OatKMea3@in9F-WOeZ9QzT9p}6qBON=J&?^AgFpNmX*8nDu-v"
    "Def9(UYEIg6^77d<FjHQYaS_LXt}#Zs^&4r#OYdbW74S%hs~Uge(i1qs^tSl&4UaJ6yDfW5ejHm#a}&qjI&Qa*(JVZm#4m;QPMYJFw`DnMCFKX"
    "CPqed^l<qXhBrcYg>gB*Y?~UZ8Hw>@Z}7*PN3Az<PNF1D$JHy5j!iHbTNha8XqJr^ziq{WfV>C^lU^U{T4-"
    "m9Px>EoL<s?A{mJ)14YBHOi|2Tz}nXWO={%3oTC)W%<1u@to*<--oKH=)y)-78ku@6-"
    "&IYi(r!wF2Ga{`wEVK)uwfc}{M13ae^emp7qT4_7TuT$b1heFduCQK#8>jt%0*h0nF4*K98Z#lZG#HJtWx~Jqk?BMkSJQYu7hu}_|y!dyu7CJ$"
    "+m6;)AGo@GT^)1m|+Cp4+vlLYZNQJ4D#T9+rs5yQgwFfTxC)eCzldQI5geS7qrN}ZOkQ>7*<tBr7ew@o6-"
    "Q!9ht9Dn)ffYOv00{BJ+~lkg3a|=1-VkRk&2QZE_jG*8Lx%UcTEN?kUH%ZU|JSw}!+VY^bnVH}VOR^W<%c`O$ZOR|6?x`$t`@_aC$uwyg"
)
G_DATA = (
    "c-"
    "nQn36>+fvST|H4S_xB^PgB@19U0!+*g0S_3x?32+5s|H82>geA*fx{omN<`Rr9z{jC1kv#i!XPp_X=>h9;$^na_2b;hTCo~2*cKYePQbv~v0pX"
    "-`W+aG;a8U1NXfAFcJja{mLx0F3koBU^A>ls`Bp-"
    "<3f>3{SIbC+k<PjBVZSAACJzxmI47XMZCLHfIoey%?%qkTr*pVgl7)X$^mntcv`lm2w@OP^gz*L&3dS!Irg?<=d%m2Vz;j>adi-uL83v-"
    "r<OdCD%I%0qX3mp-"
    "%gUi29HqEh(zhj)E=@uN?eYnA=!<uiM2XY2Qe9*cixY0KPo9saqGQ=Z1hjk&cv`cZ58Di%eb(6tBp`dZH3<?z^A(=`UmQ|H=~HyC=~zIobn#-"
    "oL2o%T7c@K|H&wWd}^pRE7i<A<sGxZU)R`kQ{v>}*XNdV4J=53}pjJ5SyFdi0l{S$e7YH9ctM0BAXme%}i`o}HD}a_&BO=-"
    "!@H^~^;Ns0E&fwc0vM`n`U%W-"
    "MOUvdqEHj!xBRe8!`%)L!aa*ZlD0Ykjm=U8hPv?zQinncejT`bHfOeU<)7M|0>~I34=Y(SCilPK*Ak>7eOnU5lghxTjW2ORJ+>yUvNWy*!_#9j"
    "RMOt?!untmj$VzxO#qZ^^Q?XXq4qTT9al@sawF@!5Kx&r?rXJeeMGaa{BVb?9KSzh~{EW6d8d{-"
    "Cvo=jvy2BJ^O5<IBz#y?)ng>mVHVl|MOJho$ZN=t=bOW0a5X7T=YH*SqTIA1|;TxtybC)E_?0N4*aHs=iU5!^Tv-"
    "&1QG|SWQ>4>bsuJYFAD{)m7qzAMLreQlC_xv;1b<UQU(X`INT(aatiQrT?|*b4SSmDqP~yxB+vqQj>j>CFwd?b!s=+>n<C>_0^xt9CWYksagOV"
    "fJg7lxn5lVeCuqp=3>fn_}bMo55HcwF5O|r^j;h^eyEEtgR=8`kM>%>rTf=)`t|Kw=WO|dt6p1s;+J>^*RK10x{Q%mMJM+0XSXxX@wL-qJy;d("
    "qdpr$p*_+SFWYbHw;I(~Kqg~h66f<Y?THMmY{#6o2K5ZBBx`a$OE-V}yPLL`H|6h&-"
    "c_eiRz{a~@s;|8t*fbXH}p;8$u7w<^N$BJ%~8kRX~%Rn&TFNLc2AaAXVK5-1)MrjTCKvZnYu-"
    "K?5UIS{j!I}+npVrdOLk}(NjN7JEpUwuhI2B*n`=hN5(?e_0h^4jIA6;9oyD=P2Jq(Thu4lNtQ+?aoEo49=2+;+WO{D>2t>3y3i~U7I9$_c%Ft"
    "C&{tPXT;55~UAgGI^VT)sVTR1WY`KFE#!m~QJAImsS<#)Bi_lfvG9uiCb96tsWm+vAi{aDW^`u<a)yks>eI|E7=G$iNp4fF=312>RuKLGoqObV"
    "iCD&fd#|kUV|7x)|N5Hm_7uLnozv$j<_DcVwRgy`R=itDtZi{`6zC?Rs7s^NY`SeNn*TubC?6(Z~<TUH*>!elxp)6tdZ(|m8#<W^v`A1Vn#s+K"
    "ZxI8)-"
    "7{pb0I=!2$1kd|fGOmx;Lk~YO?%Gur*@k@GFVt4F$N$zJHW2Tii(m3vk8kv&PnXrwZ$CO!zT3^;%n6XO(97`g6U+DHE%3=a=^S>p@}>`;puf}E"
    "(TdjkpM}&vDK2@qSi_F2`R|`y2uZZ(I!bJr{;%sm`1gy?(}$z?*lft3O#fS5xTVLQS4UoFK=$d;d6os|EA*wM+D74ybamNe*(2Rf{bt1<=}gH4"
    "e&q7G@AYdyh!tA*|4f38#u0dIPr0hxXWgoYYaqiXU!m2(;!ee6SSg)=qWi`sYMm5P`2gs$5d+D?j9~{c71m%lF^aP22|6D3AD^KExACqz7SB_C"
    "H}=MMDRz?IQAmS{z#n4-WuIi%eM#_GT3LAo-Th7w)*WgzhieK$9D8WVHs;9ZSQmopQr6L%c=sEzB3maDw7fg>oH&}UFl{)Dlo!Hb6J(ZJc1{-"
    "Fl0`2vr<L6trSc)1zfp?+b>kB4nB@8NRy9Ua?!{(7w^-qm)`&Cd!=)8_*aYGyJugmhV`g;q>plL&HpAf#54`wDeTS`@-fMRs(KQ-z9KKX8S0-"
    "A2q{yuLS>)0b68PJ^r5M=W@DKW0S))U6LXfR!s5xS8n2r$}kT9z2Rejfn?6mF(Ka#C%KDt}4Lr6fBqATcqJGz26dcAN$TQ(_|7=J3;Qf%?GTg$"
    "5>lg1x#Wn?u7H}nd95pNQ}_R~3a{m<3bvTDEZn)qmJd+Zr8qt2EB8K(sMM%{86M1UPjS&7v!pK^4I|JA{nldFJ@l@)m$a%s)&Wbb`#e{QK_0bF"
    "EbOWNrP!djnY{%i)vUEWQh-"
    "6rUg>*kG@Zb{cA(*kO#xLL&c{W+X89X{EXhyT$%JN`RD@bUP7$z@^}SWbBbA3ptPIv9~H=@<wtz?747K;>w|L3e$e?eHnG<t_KFbjKg^u<vH*F"
    "mf>U<apTWwUmu2IW+xA0OV9d$6dGL@bTm(b4*9*>_3~Ki+Zz)O02>*73@yQS7CCSU8DYW&6&_lVVC}u&nwM8I*L)+-"
    "}9$*Z*<mxld7=X4p*065rJKR!v5uRs$Wy$;)TJT*msZ)P0nT_B>sXAox1uCb`)XT_A7YbPJ>unyJKzf!1&|y6#jIKIe+}bSwH1eyAPQoZ?ofkh"
    "iHQXzn{j6O}=YPzxKh=C*xBzwvJB=CP}Aw6DhP}$EV|1%8c!i#V>v?{fUAH$BBy9rbFt*-"
    "^tJoVsk~WhkSC9Sv(d0>CAB0IOz!qGWD2RKMsc?ELp$AoeES+@gW{F%OTUqzS)rL91%T#aFeVpZ>43k8@%@AVB2px+uI-"
    "s!5Qe;bpjHu`8D)BM;q?gGne`qziZkE-"
    "%n3ouFGbFtdCc4_pnxtgTlqZ2I;ad{1#Su%dPk@%fd{&pImt_(;<;!6z{B_L4Q)3e^?1dN|N@)s*axf;+w90*vl4@ux~kZ(2u%vIUVvfos0Lor"
    "oaHR+G@xb3r^sikWB7kSMki}tk?+Io8_llwxeXrctXboI>ZOp%Q@{WL4!~Og98Mbi2!si8c9zjDeT38gmz82uf2<qk;gfyE^{ZqB$CuF9c}|*u"
    "8b-tS}7iZtIvae=tNETi7=d%lx?j(vSins$<FmGwpYZ*xJwxd`NLAPGaRzRX3Ft&r=EU<GV{-"
    "d6^;(70y%Ocxd^TIA+XhnAbH|hhrI^z&E))Zf*x`kf>J`cL}xlVU=rj@@;xK5<&;O}+4<g5ys|oiGPlKfalg+Q*Fm0kQyQHI-NhXrDZAcoboUT"
    "!lkF%}F(A~*=Y0EghFgvf*T?XMzMV|3*#~g5uyCy8QP6~~9z+VxruZoPNj^bG+zVHAR(wVk$?Lw6StzNr%g1#%^}M&5bEh+1ZS^03B{F>(mh+F"
    "l*9FS&$d+&Cq1^56=!<Kz&L1!e=O!zhwDvW-oA{mY+j<%A&L2}N{J@7>Td|KnO5fXwr)##j8d(TDGJL@0<z(OZ8~wuG357Q~7;7lQetd(3!T5l"
    "4NsY4D?RVQJfl|VpFj$6U^!WWcfX)>sDk=`s1q<PU{CNs{94G3V?Dxsul|ctEllfdE>-r8%8Vkm`@XE{L#@7gY*hyvdch3`l+b$-"
    "Uqsp!jw(^lWk`ACMPSbZ*@#DzC3$)X#lgG)d^jMe{lc%fAh3NKK%@<pVu!9RZ3k;Q?PG*ng)hEk7lae{UAd<6rtzLWK2sRi0WA=4els9xcYk72"
    "X`uEImY=&;7F(u)f>s*5asOTt3E9u}<p~><|1dP-%c;1|}y(#jC@VgvGNQ+a?lHD7mUzTTzB~b{$<KcAA^uY@D!f6GJ^dH_No8u>lmvCm-"
    "4JqlsP3ySo&f4b0E6U?2W@0Z$DoU)E0-"
    "m62`iQdZxNYRPJ#y~VwwickvzR_YGPw>!WSt(bm@Jl_Mejz|qW=%)q${r7zJT0xqO9{<a{Kl1&8v{Rmppe50~ESBi6M7$^7IES){8X*-"
    "7WATfKv1RzCLyukHB>=!+Fi8Ck{`xjl@9f{n)?D=IV~~?n)U4@jt#_3BtCI?&M{E@>4Aww>;rx49@5=2{o{%p^@p}6gNinzFx!vx8>zDc4`~c@"
    "q3dqFuvFYUQ@5Ola>*C*SY`3>$r}bn$}~9@mDJlL+Af^=?!%5`!0uY@v<A!>t9+x4OyF!0JrJXw!{>&!27z>gj~vOb(sA{y8e%UUk7E_1UsNH3"
    "MqS?s6sV~_KRn@9m;8jZG+CzV>q@8X)|C=*xTk`WTBE_+uV@v6G*<Wwa`%AuV(Y8TjEQh)3cxc7v#{nGID}XBP1#~$xUEE@G2WUWukoyD)7c*<"
    "V^3pKHkCl<O~whZ4e{{tBbH!F^+7<hZoT!wq?U4q{HzySGd$<9@<B(1aYs9lERh&wxy65Upatf4>?06$#-^AbxV!-"
    "JS?>FESU<MNl;ub*F|!+PML0o9!%GPG7UM5Zc9lVG!GalL4|z+k(X25y$pxqEdcw6F}bo`emLC*XFB=Jv8V)NB`Kl&QZgB(<D1G9KN@*<xqI!;"
    "4F<H2L11NgjrZ!1Irr5K)*J3${^fLMyx*jk1+LSpb=OrC6<~+`)R=p_R2|*aFV4+h74jtq6ar_bF4v-B88-"
    "XkjXdG%Z3Y;X33UJ|e8c7+Pq!%f<SEFPTo#ZI*J+%EXd1N9DWn%shU|+~UW5`KFT*y$AufFR11)U<RxI33f$O4}?5kGk@p;n%PA>&P`NF#pyFJ"
    "~$>%k-PRFA79_%)?@uF({{xv}Y|C)*|^AQy55?3~W$h}YLCB?;3G6<cdXJy?zfq>~r<qUv0T;zO&bNe-OfUWAGj?DgOx^ly`M>7`r7Bz=X(G2+"
    "Md=p=`rBi+R{1(y%TkmuEY)vSs#a63dD7%hv_;6~=+Dp%#qI$;)Qb}frS9N*|)%|Y>Y!$#}%gbWco;}B{PA;kk=1K0uIM@+$S0kLuE3z0tAS;I"
    "<IGDn9PdIs(}&f$<#d*>8;CL|e)GALh2h^<v5+Q0&n+zOwQ`A@#3yWH)>WGM5=a*hrIb+lT77!o<7N1$#b)5lO^mPMv~o%mZ4@l>&NTghh$|H)"
    "B@@ofCcHbyE4w6Y$GMHFgrq1Xil5PXb)i|v5hRV+~E#eu)zyrQ7(h+7UrRZ1e41ss*qs*l%jrqdmb=y`U{H+71@Db5Oab?s4+Js=}TMtjDJ>C9"
    "AD@v74;tuVD%3=AMAn?%vC=Vl6X;&|z|sO-"
    "5m1KKA$d2H7Q={@m+k_ZJ=JpZ7swLoJ@%N17|msMr;*kb^*Oq|EcfpZnD5d4CO4L`u5!h4J`>3Zq?jQtT|s!Dtuxe3{HKto>LeU)^!4hic_;qy"
    "G#zzJ^NDJ;wPm0^FbbJtx7b!3mjUsyR^Oo6Du$+cJlI=DOv|5b>oF27WVFba;f^r_Q24N}Z}@)khfH7NX9hGuvlb_7uR;e?*OjPA?5x75BX#RJ"
    "#w8$bkEXu;xbP!s-LR^tIv9Ihn*Jo5|H`EO-aRqfcp9F?tb4hiZh*{Sx#h83!duCEpsuKb}3EXd(zaiY}UGE{M@V-"
    "OvXuklWNGiO4PSPzgqFL<F4s&jE=ew_r$ZGt1SAYg^^+Q1ROVw4p83fq<nFjY2kw0!n39PT2Dp4Vxb&aciViM37y<*c~MLIB_rJ1M9Fbe{MC$4"
    ")W?SzZz!0tH!v>+Tij5TI{o+|}0*$LPFD2S<+y{;%a}tOW}xcjkJNLdA0nI}0?Qqgz=<hfRlCNlW|-OT&vJ)Me$MX){l-"
    "JH7uJMjI<tyBX?);&x2KLssKpdC2;W5`IA?CbNlFHqeuf%e3YU3p|R;C|G<4coZ1=NkMlw=+zGfNXUKYiW}3f>4o@b43Hqo61D}<CuIN%Btj3C"
    "FSDMrCMvGonIly=4wvKoXB#XCQfY)EbeJJz%nzxD9>?Vd#gw>A|2DamE0fy&=IFH=X~CpWiTe;)>6R&><(xMF`Vu$UsCFka6t0qjqI^NM0Rz)m"
    "D<6IIBF35(7paz;%^)x-iP%+94|Jy=zGw!_j(edW;xO!){={&C)<~Yy7?kqKns|SbSNT1)ZOUZKJo!NUfgN(#^k<j{fSH~6W<t@Ky#Yd9Gc^-"
    "k+LW^%%AU3Xm5LGJ{pBNQVR&dmF{8(E%CyP7G)EaSv5r76V8U#Cvpdv<m^lF)1aW}NRPZ+l3+8BWjlJ%TForuP_5co3r$Jt4J0RsFINX3y%jIN"
    "W>E+APHVJxhrEj{P1(XJ08Kz28a)3t|pldQE+F2RQRBIYsos_1iyFGTj1R{knPsb5#(605S?>vi+kPQGuIqjLNA;xF}Q^0Q8M!qp6Z6+*jhW#-"
    "s&n@CBc_y8897tt1>tIk1TwHIYe<nBpN`GSb6dVJ0`-f03R_HB-ioc%|3+t0$_)0J5LMSvETy($@A}INF71X-"
    "#w?0Hrka3yh)LP366BzJKy_{m&@!bZ$w2PVWeVk*<B&Jd<Q`u9b*3Bc3b$v<!WcW<--"
    "=Unzr35elXIlTkdlc1OD0kzvNFvU4Yr3jQw8$?4n(0l~3W8IC!BVbT-RZbO-fjNX%^k-"
    "HwxHEm%jQESWd!}J#8191G7%3Mm^Mf^IlxA_MNB=&#U?3;l(>1FZIJ?GAhhB=_Pc`7adicr_IfLmY_4uf@%`u&&k3VtzbFZt^#f}!**QR6a7ve"
    "SczAHa7MR>8h3IC2B2jRjH4)j1PA&l-"
    "fogS7j9|beJV6e1%SO3K%1ThFqg6>qY^rrcA${rnQo9r1${D9j$!dnUbQDW*SsIMnk0py#2zIp)!epu7e(Ry|C<-"
    "r0YS8$_kKy=3bZmy6F3NiBM)Z`kUQf0t%-"
    "8G}z6J{7V_d+#Up@c_rZw2vIeed?E*YfaI+kpJel58P3D|KVUALX*Y@~PdEpDCtE0(c60*;RB2r5YH%3!o)TOUrV&Pq$6aKSPN2*it}+E5*Yx?"
    "EJf2h<QNcufbwmVdBMkT0#!4e`9xbzZW>HqHWT(i|5cya@{d7`RZSCC`aF05xz7CTGi%b8+NTgYn909#{62=7R+u2lD}1Wjq3Tk#^;yWi(>BDZ"
    "2ab1fuK&70tmkCZS!T$0BgFcW#71#le?i(H={cB;!v;so=E7a1;u0HVArlonFetAR)dkqEqfbY6?4^RFhh>HBwwyde}+NOx`IRIzMq?#QEvr%-"
    "I4}7a$?e;b@jWz8giv4jh}a;{b)Q5nhAyJq72@_dw)=o!Wn1X1Tb#6U}oD9EXgWXjLyI-"
    "U2puxrU;!N2c|h9SHMMbSnVuO0ido&?<Q`h!GAh1t9pqJfz(mK3H-ANeT$HqYp)!&O`=P2Jebu)@>VGDgEU4p`17=(oSu&n8=BC;vj0&-"
    "eMi(y$nzQ-S-(l8S8zw%FsJp%5gnrYM8sH)S_EMj9Ejod0G%cZR-eLv;b{lx}AyY7a^|Z_YPUQ&zWw7pH+3DP*0TcrCblNU-IxW0x4~?N+U#=k"
    "phHPM#sjrr?G-8z*=^sWV|v(eUdFNG_0`!bfTAE&49s#BbSE>16EIRx^E}-"
    ">9hAuIEJIsNzMJle48r<i}=79RR$$rw(}4pP^H{~mSVU>(%B#ieT~<FY-tMAB>XPfJc?UlBx0gSESC+ZAcPoU4AU~+HHgQ(zPK#XI8ap89v`1q"
    "nVH8Fzl!;GAV(R&se``A$Gu@e@ODJBR8xSDlyrqvDwn;C9?2AyZFB=}TDKp^X13hpJx<O*ukHS&Q8GBK-"
    "6aVVOEx44;xkCl|4<mfKU<6<tL@XruEvTe>M%U4!#nck{g!MgJ{;RNxtz;)(n$+GEbt?x9POHG8ajMW3odtyZpsEyjk~VOSJ&{8_OQB=1j#owJ"
    "XM`#$5x1M+o1-"
    "B%)TLpu6+#`^bKCbp(3zd3HVkL&_j?pE45eMJKKRvcu8!R&`ihq65c6h`M06JRX=7A(xny17708(EoM+VZ#%EgtNuG3_*{4}{xNq7d8eJg+|;#"
    "51>1JKBcM1XicX|JY|fL|Ee)=K5v_G`J?d9MMqpRv%LJG$uH)vTFG*6D@qm<kT&qrDPX7N1A3^DbGa-"
    "f4kJm*>U*AFDb$RsN&r9+AvXnp0=KT}>f;MEmC*3xGm{L!EH$wl`sZ)VF{2Lt&ed`<9V{6NMpv-gbR3}<UOb$cfU%(^f>h??EA5f}{M9XugWP7"
    "-WsWa(n$qE4PHrJ3A(MuVrG$dwK<ZUlXNy7Y7g3b;*85R{7Wh!kg*(P=L6fLxe#WX4?NH*!Zi@kk)p_xPOgwUowSSkoGSky#^a;B#x&e2<%KwF"
    "8+LQ*C4h`&-"
    "`RQpRrIx)YbF1N~qo%`p&=)5PlU0kPt)IFHE$WuEztBOC=W~c}UZl|p%;A@KiIT{1H$GBt=Gm$vzAP}F>D8s|q01&QXY2k7%cM4VXX!I9+GhTj"
    "+lC;$b*qgZxDgI9u)J_$DmO6K7J`v`CJvTf#K-"
    "i=_RL^Q)buFa5QD5)+DGymC#XD+cCW<(pbI8RlGX$ysB9!rJ=^Q_tEyz;l>G|AJ)Y0F{>C}rS?11;x_U6Pv?u5Vc&4BGG-S!>-"
    "p|Fb#5P)0OIqe~2jO#+}T7buPT0jOR4geZa#%)??GP)f%tPV{al*Fi*8Q0o%UBHUQkHn6OOLIa&qeH7u66pv*aeDZS)a}!}LiV;@s-"
    "yyHPj)#Q?NSKHAO{?ZIQ*9TUcp9c7;g&QQc5V{+MW`lFH~gbd(XLHg1kq5S7t4YX41b91XozV-"
    "zz!Hr@9F%T#bnnBR7nLlhsWVM4Fyz`i%@8PjmWBs<SDO>&5^;?^V2-J|tc3<dY_WP>mt8uMjQfzoD~i>2NsK-"
    "GF4{uk>S>n?v)6sp8AL5MSeNo&=djuUQI(7%S)-4Jg%J5OPH_bC5Kq^CLHZ5Fd9q@b$KuumT5D-i>Cu-Zzt9DAaZth%)%OOj|9KackZ$$uT$8w"
    "@{zsZ~nj@3CX#fP#{STE*DJ(-gkG8K;h4L@w2`X>&nNRcp@3Raru>P=Ae|gSw-w-"
    "84L4C5k29KQNNtU&ShzVK}!e~`xX%@EfP0gyp$J(`A@P}+OFb|&og7M;2PY}zOzz`jy#u02~_!`eL^LZZR@w}b*e2WeP?DujFM^-"
    "wDt6z={!0O5r&FkW2=dS?z)91HJ_0(Kc#^<xFnC2#3<EmTSbx>vDa#{pgpstvdoZab-Cd%`fY?^JVq40Y^+UvY=kdcpIgjQu3&dAS5UkMM2B#!"
    ">3Q4LC7epn#rfS!<#EkXfeA-"
    "9+l5wOHuoMj(v;}tPH&%5rfOV}Vntr7QVp>$*4M$4Bi;&icfoKwz5r{^{W_|V&|G2Vb4fPmb`FmCX^2|>bxxXTsu1QM198v`jWFnjG#l2=xlSa"
    "eZS~DnUCfL|BPU$PFA?O@ci%pYq;{c%P-g*F?>|ltzck~PXdZK!?AurIw&=BQQ(-"
    "rha)UbXv@j=?|E}B9HQg9hLjK5Y9At_K7Eeu@qput{>RYCS$!^F{r>=nQ8Qx%EkubpoMO5&Unm!t8VWdxjo5l`AAgF7_N>iaXM!29fr7F0A=o1"
    "Yo^6+QZ%R7}@bp;e>S^z)rH<*Hy<YZrFI2bkAqJsBOxtHA!Ka>Fq3r5FLSpx@<<~EvIXxq4$Ik91Nu~hFza4#1~N246?axS0^bx}+E58V?Nuug"
    "Doy<2i^LE@Amv6sS@IOBi|t<KQuTnuw7p&lu2gq}c~Oq~uWI+RZJz2SgBE<HEjY|X!>K&b_ZDS*kgWXf``yVnUxxIuAar(jNpLul>|&SdIxi<V"
    "Rt6IQEx*$CJQ-"
    ">>t^1&Ym_xPKs`6faat=(!m(aqHHC!e5uwG)N15QcKiEa6>15ZU*c1LRY${HQW){R>MXV+~&mc7pmYklCztDw+IE@yHvl8JzVs2dSVx6=Sr8Aw"
    "$n)99=#OOZ|dbhcikL`COTL>6zLzzpQ-Gr*5X><aEZpJ5k${@!v|AlN~<0i_8!y@3X$#%l~IFuqXSK|9IZkW<BorA(hQvMKhy)MOe}(58Yg4~r"
    "$dMiXT6(cTz8r0CG%B|o*dM6?iYqFMcDubKCPTuH_d2WK||>L(YaA_>-"
    "s7cA)}v<dsZn>P;Q*$3Cg9P)NnyNfz80IU6ecS$yEkMIz%b@HWEU!l>H~{9W1%Nce=s6gDB$L<aXsSbcXd?iBjC!;&>>jKm9)5@j+SYfy^B2W<"
    "YDpY1jQsLk%3OCmhVzBI25yd;dC2jjx)DTg}%?Q62B7i&!sOXXf5E^OV5mxLdM8vUTCcY(#qAaL^~v?3)X+f77L`kIQ}O<Auj1N0@A0k(t8*oL"
    "#7JT5rcIkX&xoMMjaRyqM<;llyVzh#xt(r&VtD_@*cT4LO?A<M8Mt2NRyLpBEsw^bCrGH=wDZNb3+B^Z2<<6{b0D1e>0S&u~M>Ni)NsIO#wRAI"
    "evo_pyT%7v~aRB4sr>DBSHcZ=*zFXdVByE=4~O1I(O@iXN=Pm$2F0k?vn2B@6Y_RFYxvskRrfz@)U>HLL%X!R1iCENp$?ro=kG{r=;B=vZT2^X"
    "&q2PU(-A1^KMSOJ%cx5ol53xu0)GWu*{5?eK*LJ?SS`IW?gurLP%7r~M!6Z@Z-|-"
    "_!nKA`X`WTpfchaQ?Pi!k0@w5KV|gmi<RG75rSoIK4d6_PKm-Ajcdn-K+H{sBpMFVuW3e-"
    "Y?SC{xog6Fw9kb@5P6vJ#g?Z$8s5()*f?zIn)r$I9;%{xa01m93~+q;`0NRX)T1?Iq>b$g$BHW8$;S3x2nQ9!ZsW#%Y0C1u<cx1;;O-c6y{Z-"
    "xZ639P{+Cnd)-"
    "`3_eJdRZTIl+{~=0W!=YW5<D_HfOQWrJf8KFI#B>N?6v3=aZ2>SCDKIGN8}TiP^%n8Eiu?MG?V{@1AxDwF?NpL={#2RwvnmQC#OXH@3~v<HoC("
    "&t%Og$~;&A>0IGuy%b_82bbD!#E<v?f;C&CmgVxHTGN0;})X!5YQKDaTP$jIifVevXCJV6IMPN<HsH^5_z$n79<lRk8}`*&&?U)T*|G!?;>7F3"
    "}tJ;6#EdRR-W@k;5L@<MSQz~`hhj@$LO3-`DZoc;#wh{G_P^2|r;&_IQyE1ait7*u9hjr+ERuCRpL7r-"
    "k(P$*6C^cy}<B^RDPV=mUx`?rg$bj=<$Ev1m*0n{gjQPx<&*ZsWIgN(14`h(|lGhhn;$4mIs_ak+tDSGW2%B3d#e|W$~f0Ci~8QwN2`Eb6jcSw"
    ")7s&szBhswcmWn=!xdF!7h=#CY_@oBLr>f-"
    "@G9tnUQ!6e$IcgV6G?<+!1r3Z_*raI;QP)<M_GEuF*i?@RwM&%kB0lE^#L{BP&WTnk6LtnJvup2XO7}<0?>f)r>t+%+0eD#0SBpGi58fjV$vx2"
    "(RNh2Y&G4j<(->>^(Cu~;ZhboiU%K}~$W4ye9Z-@?A9~Thvd+YMty0VgF+r2M{qm|etd427-2xhq!<3Ys-"
    "{2P5i$~Aa=;T(IlRm1I3P+{SiKVlVTpZyJ0@w3mEVg3$R))(aly0qn~=qw`Ig>aLAfxERzm<zDg9<cN>yb@sR!}*jRVq5KFfz!?v4UFUbk$4LZ"
    "kKgPGkrDP-"
    "zx~r-D5)vxZFg*h%4cq3SMb*^o3MkD*r@?7*RaXQN?}0}Rg1!a;MsZQCX|GcB>-BS$NvGO)?cgQl*!9PT>cC{jt;7;vh}B=@b-WRRVs!_Wn-ti"
    "_(_OXiZHHC2N99wRlhg^dk-#t9shFf;o6M?yWxC8^%`1L%%obzrnr{v*2l|C360`-"
    "v_8_2OE~oqm;@k@iN4`86&hET{P8wtw#RUyC?&6pQ4ocpxZ)-}^Y-"
    "W)24HQp9u{wcy0S@nwB6I@SqW!}|Gg<^cL$((Rj<qnF+u8F>$W1cUy@|;BjaZJOZa0>B?WX)7<KR5cAY5Okpz~yg|D$r;j2)Q3g@vHPXGY%l)G"
    "zxba#Zx0k(3yktF5jT<L@wq{HgrJ<WvbsS7GrT+y|e$SO4`7X|3wapqn<jR5dvLee8u^D1w{OPf5|nl8LxPt(dK38QhhJ~Ox~t(4|I>g0t;K!="
    "8*3#D2<Uqt?goG)Lp_KJW3_4a^258z`r;h+sO(%c;!F&-*T_~eK69A&??pL~ccQ_$>Znih&+1g#+Rlk7PWsxfY(n`l@-"
    "SYttY_r1pO({!@KVyUTk(GIsPh5}}MAz<QCj+qXqT_!YjD0#$YBT`<JJ}17><gvv2ls7_3?vS0W0nl!XGKKY%>Pa&@6=9(hQVx}WmV3K@noT6I"
    "p#zcgPn@9O%C@jNQ#jmhmmtiUrt}PcLmW0?T17}ozdC_TsT<Y%s{$#=K+KdaKu*VGdY>aFa&soCH<w|#Q3fpy|Hw%HG+;o~o5+$>FU+|)ZEZ(5"
    "%f`p(c_i5cE@&^h+uN<$;>WfV5sE3w>y0GR@M^%c<Ki6-bvXV`%{vJ~H=L?;HuY^NjI-"
    "o)a<YkifMUtW7l%n!$K@D=*tVZ~;vaRjham#UUMFPzK5h_t+p9sHiaTI15#m5a><C<uEho&T0p>BG6uP?G1du>+Vdj`SdkH)8Xirp?;Nyk|P7S"
    "m;ppip>3l?Uo6^9&8%936*l`N^G&kn(-ohlnJ^N7t=x=ZcVwDSG9Dn%d9+M%7&M(j!zxYp(W-"
    "ddeXJ|zND3P?CAKszpefd85(Z~Uj5JnHp3X=O(9Bx*^$8oL6Qf;-moB8RFN)p9-"
    "hN#UWUJJ;mwjX^Mvh?{3*sk)#Btf^o<sX53`(n2b4SXF%`3J1|z(k-"
    "3o#6hm$<NIU6w(0u{4xwszrzcG^$OJ?ds(JHT3Cvid@J7p)8q3_dPF@*Z3Z(6jMzH@c^~E`@c13AjiDC+P_RGY*3ZQ1nwkM@|oz?_0zJ^2swrt"
    "j{YK~TRq7}vWbY-(cx)DZZX%3iBjEJG}M-ybttu|Djzy-"
    "_*EROx%8SkdVX$%AT3ak*Z&hTNd)Am7ERFe|ib{u9!BLeddrIIUasTCV3H&XHOfO1}MJNs#xEiyhpy^x3JbNLAskjgb^@^tPj-3=s}_#-"
    "alV_eQv))_U8v2E!At<X!N57D}FI&T)YTMju7f&{+&R4e^-"
    "bV2CS)|_#j<4B#Mg~vle07cIMBSy9Jsw14xg+UogOM_&mdC4kb3kFOy35B*#<k0NSIblWv&SjUm_QB4rlrfuoDX)bDbG69WcBaR@i0F~5)I(c0"
    ")pYj{2QryAqN~4_?Cz#au2)@=lvzef(~a<|YJnHjv_QzfofkoESD<KJRT5o|)n0(BK5>#AjM&<R#M!2I9n=Uok(PMmO^3xkl8DI<UKWENmPB-"
    "a%%^YQZjj)#04s4|r@)f`lHWYef*S3zHS!_UX7rl~I?1OmU=a=)*2d^YO=Z*?Sqo#`*7Zvct6IAOxe3RF1~S@_ebRw+ApY@V`@B=VX(v2fRs8V"
    "MwZ0$cHoy5euE(bxbH(f3JFqAy@n9pAgVwcuGHC$V)(axHv)P<noNm>T=_crQE{Bm&`ZzoR7vdU|Aq>E25I&Mj>PjE*pGm=os1pJvwIuwCjMaO"
    "9r+b>bTn{O|BQC#{RlyX^Ps#zRSEY{NxMY}XMH|&ZafF^Xi(p#SCrSedJ$9o$D-"
    "cTea*iH>COklD0T1Gg(_OfzwGBfzibyEaSYGu_NK=ttjtZ8oLbZluvvSV1L9Xtjh&D!{?06e}0cqVS7cwIE#e^&j@-"
    "p?nvNquGzD{kKWW$z(kV%wLtv@oXjs*7WQ_O?qkhximA_u?aWYF+Vzx*lyp5X?W9Y74>#o;E3mxlyvB3O(0%JFwHL>6SjXz}5$%E1sy>l3mEcE"
    "UPouI|$Ru%0x_x<Q_ku&Lge7U4y1CgRu2*f*t&@SM<@!Ux1b;j^@IwD(}2FlYM5?SdN}HVQU7IyJBzH(`|$S31_&ftCEO8Ls!?rd`^XKbirNLE"
    "7al|3>E%Q7qH<*9kg5((BHzy9te-&}q6sTNH3u5#o?@jU1?UZs~hp3e=(|Y509mT1xxXj_j`-"
    "z)YqM1>rb>hdq_H6@2afn6ii9L{Go#F46BoUdTmjc{^Lg2%4q;L2pFI70h0!+B{=(S_O;Xc>?6gJwvRARSBsXnZ13}G4lEl1+0naQnyTkG3YB%"
    "0{wMyBmj4McR$_dPZWMFk?!D22^p^D@1%#}*I0KLl!8>0if1^-P5}4Im4Q{cMkG3J!N^Ubw6jq3s!qj}-"
    "WMu`BtOm9@FmjF%Qj8>!lWq90AC}lf3pKnE_V=cI$~a7)+i;~Wbbex9)Lc61h(~D)tKC&{@xq_^fDYKB2_@!Li9@Kg*+1g)L&Mjd*O5+T%lb-"
    "3-p90#ErrJ*e32Y$~CgDXezmEOf?!d=o3SpgWBJur<;;z-"
    "Cxd_Wk#Q`d0jC=!zoX2TDDz|s`~oinV)nuP1Abjig1MWklor<94Q4CaY8sPHVT2$jJ_HH(L8;g$=we3pR#2@r-@UoYV$Gq-"
    "X#V)<$Q1a7<frS1q>|;O}yCoE+iK}K4GN`;~{aRVbH~wblAF^bD2rrZGbRT)@w!EDUk<RV7*c`pq>T`w*_q?KzS?(M+*y}P`kplO8=dL5a2)lF"
    "X2lm{Bc}59+v&k9`~sG?T9zji}6A6gORw>-$jY*@}+6wr9?}=e>R6q6D*!={p;o3t=_H-"
    "#LtNW+qfB>@&&!&NoAEI%<{`+>*un2{Cn!+vN*5%;oLr8eGu!^Jnrc1k%K7)JE?lo%#(_eWi(CBq^Ru@6$fUoXnR=$svBB!m6Y11<zaS9f>NB_"
    "W2JoKD*<zN*bJefKyTn*C*3}&%G0G6MlGy`7Q3o{?zGJ>gR<1EO^##HO{Gf6&hzZFlao`PVj%^i0jJ&vUZ#7DVWDbebpiQDq}H*BEfQNwv3k_Z"
    "b;usPT?5$h`zal9vk3Q~-F82G_NKX~8>uCzXh!fX&e_uhH!raR45cLd0zD49!V*W`Om|(wG3`lQw?VFBx~9QxugYmXa)@YRx+cr@%&Cq@W-"
    "GQ+(-`sT(bWid2{h|_-C9p;)}WXOmnS01%c|+ihmJ%PWl|>>)#agM<!yg$yf$>(C^#wHK!`mNk!cBaTr=x-"
    "=I3@Lel2LTfEQr{=gglsUo(bXx6s0V17BT!ZI4p|bBmY33A?Hg_HN`GVcZD%p_kRtUZGuZFM+igKqW#33*fC_aax_mg>hHmNrDS4=`~#=K?v#B"
    "!g|fGEquXbI)$TEHd;h-VHKIlx~Y~GAKL4iBUJ84;l1Vamnab4l_!c<-"
    "A3O{lR}vwq^~!iN~BVDo|eV2Dl)mmxe<gbMramdk*Wn5aTnooCULRA&@svf9m%x;0btiE7Le>3mGufN=HzCg_~IU4*#3_RIMxc)_pCJQ?_6Ot%"
    "eRR-IwmktosG1s>fc=3suA`xtq>-(9|vufnQzm&SfkJ$2vLJ{@FA39RLKP)HwhXzF;md44>r8>yan)8qG~XU|GnEI^sA~F@-g)<-C-"
    "94@d8&Q)~Q2HFcNwa_3)8yEK)be8)ZanF+Cl$<Y;M|XE6Z1TC5Y`ZPFn|gf3%XBR4GDO=C3vsM3e;%%mfMj6tO@KhV>5Po*Vi^If+3ruUU`m42"
    "h3<Px7F=f~I=y|pw~+D{u)1GYow^hA8rik(zIS8?u~F$?vj1GprQl$^ETEs}~ac^phFbShwraqJ!!K8E83l*M}B3s;wEy%?6*rDXOX&xZz4M8O"
    "Dzo&VyjM^u>P)qyEZl7i3g{?TR()dI!{mH78y<Al@cw(aJ>hDmq{&aMu-egYRK-lg4ec3F<kbPRKcfC*+YNo&G@HTmeB>K-!1*$@MrQVJ-"
    "`sw2w^Ulw?6Q_~IjiL$W8ma7LBJfXKfgp!Ur;W4Jk4YlR8=c5Vj>#0m?lJ6Tl)tArUHIRIq4ILylsQ$V>WC2;HktgqK5MSY?u@&q0S%(cka+0T"
    "meN%=`l8VF_N8VsUJwaV)O>cf`h0@SjhDUXrbF)%(tm{q95VTC%>TH88a3OT=DCoEZq8kbdLLU~!gHsxu#&Yg7$so&N*GK6AnpC?8Oz|ubt9^U"
    "+iNAFnv!ijlZeF@+G{wKiB#P8z(4q+A6P^~aZAbk$oxuKZTnfM(s(W_KiZVvIu<{~|jM1f1cXn9NS}u2%f(mvJ08^*s!eKJnn>q8bLT>aMBUm#"
    "nnIl}V(^`y`tY`okH=XVmwR|bYW~T)P^)gEwEvwKxumaqmhTKr>H^>tykl|NZ@-iZ!(<o|e*U{--"
    "J2%c)I5)>4#F5?K&1?W`jBx90VXQ}ErS^yZ2oM@as|s~vMUc+eD^O&C8)S>sdz4Gr3d6cCQW(d1Ovt0(9(p|b>Os|3GwOtVkPs2uWlPIM&EmWG"
    "geImK6IDFh%GB*mFL>EyvX<eIc3jD|-b)ReLM|an#EdF2wYI@%H}4Q`yKyeUh2zMS7?n0wLpDI$zW>U(PUvPdm15H|)E$HP7(Oz{Ykj$DLc0)-"
    "Laf01IkV)7?#$hAE9_(3&a8DSVe0#x@i~0O8tF8{BJ){h0MJvD`_uLqt3j_sNymULb>}MeNSc^6Y69(fQxB69-"
    "Ah&NbGpTs&KJ<6TpBRE<G480P-"
    "G$IMG>!is*x`=#v}q?IXhMm7?u(DZo&#0W^N*p2tfy=VkQH2n87~kd>rgMi$M5nOa!^4n&g$_*pk$~qA6!RXyf$IGR?l?rx5B!!bitQ4?N$~9I"
    "I#-EIE$lsm@>lGh#O^Amw&ZtDqVd#61y%bX2R>z9$AYRZo3LLC}bUmyKJAow^^uJK`+0TFNQWu<0f1TmYwe-VwF{GP9ZT+%2LYQV!nC@Sg{Gn9"
    "ZuAb{^k+lPm!%IF*rAFiRP|f--#$Db7arXF6|7S9(}SZhQB!*S($@w*;)l$erIc>V8FvnB6KuorA-"
    "@*NJjeWZi|Dq~AdF&8K0wOlm?lz0@g@q@oEYYI`oVjT`E7<+jBW*{<gHGr|#lbg`^Db%!1A$B+m}AC9SphZ>#h-"
    "LWxrRwO{C_?f0|#7BCBh2UgGghdC-C!PCms!F#4LrJTHtoaEQ8U3M9I4L%h)6;=4j9}tHKClvcXkbY1T3BT59?-EPsmAZV74c_9zd-gLB3w05q"
    "PYWBR_ck~g<F(y!cW>v;msG1(t)!~--"
    "hYkjR8ZL8TzL=V;>8==iHzT?n2W|QW%dEGF2{is9kAq;BxIa0Bu<Wg~#oS;y_0_65lwEZ>>~gQoZfXow303lh2~u@jN;GG;s&wBrbW9H`72FBS"
    "x@i8J5j9o{V?8d>bmyT&v}YCARtBVvB{-"
    "YIOYxp3Ws94uiY$h9(kWocpwDh%n)V(K3ry!H4*;x&8Rfgc<kpq|w5@kUQAi9Zk_AVSXe7)<s{p8+Tm4f<j+^$t0$Kmo&gX!`V}f0=<VgVd!Q^"
    "$avAuTe`t5qC<IU%r(K%yMJ_nH8TXP;#~4Zu*BMJ_yp|m*#$_XFOVY78d;xdZ6phm?Gdw$(JkR?z7+#<m}L&8l6we%z#eqLI1`0#0j2?nS0f12"
    "EF5~fNfOf4v{L}25ttGl-"
    "?>o6@VhY~B_q?658Z0uHJA7HG(Q5(EQVk07NOo{js~+1><QsOyU9PZ>1L#tx%AfJ7|l~PQW&M;Kqr;y2m`vnhBS^6866T8-{-"
    "mvwR6`pQ{=5_Dd_H2`H(rfqD!Ed3LXW6q{>i^@6SdA7orsHo&i-"
    "|E&mI^5^S0_oOrf+=O7@e5<aS~&`7Y@&|3UlartzBfQ?(FhSu#&IZznTU&My#ftGbcb<b4K_ISb*9L?q^gJ^`Disr;)9UUU*w2_?ue?`#*t{O?"
    "TdtIO}!)Dp`PoEU|m&YH%TQZS_3-"
    "MSb*dqltb$_obv<V6uR%f6j{*?F2t3eu)A7WS<up<>WOdc@c*~|fPz=vW$ORv>@q6D&s%S9_9)dV6gagm7J&#hqvd$k`LwVRnb@7ya?hYP7GZm"
    "ZdTxf=!?%0S$q5u0#Oart8;llNHHo23{=939kp{1?NAa0d6CRv|JLYcykOBa{cMw1ZfhvWv-eYSH%y+FhblRgHa>o#8pAjb6ob^e2lwICFRIJI"
    "O<(l}o5aDVg~t%WX!M^+4k*S@t%=`gmPs{bEg2rS;p11!#9P4$uQ%xHHttrm`mC9yN?FxJDhiX1*n&U+LgqFL77qAVjsdMnE$yqXb}7ec3NS*E"
    "rAr4N|b==eUH5QG4(KmR&YX&Z-P>>zl7_qYjqQo{!m2lpEZg3Uj}@*g+WjcvuSg4dih*W22Vqgk-iGj>bBhNPOxIS$%BZP`X)?(_*+`Sf??M{C"
    "Ze&qcCW|lhB;E*5^WGbS)lJHeMG%d}j#p-"
    "6cCG<m#S!t41xry?M$6E$KcQ)l;M#_Ax`}YO!y(Z@Ig<c(@G+`eUV!9&7r}{IvAFJt#Ija!rZBt0$yo+Dh}lyD<0Q^t*J2@P1mZ25G>Z2&t&3M"
    "?bt2r&+eGt!5quwth!AdvIgY6B{W@bVJ^e4aE{*``MW;qL8#-"
    "NsyC)iDm)zGp=&dc~MzdXy#)eNFInw<cB99?zFc4Rj|5K;Ap8n(F)t;z9OA2DcE=}q4}`esbX5c`W3uXoxpaTu=k0Uuul2uq0oBXYe`ozGpN$^"
    "4Erl`2ahe<gQ~QFVN~{Zno(ACsojK}=1#bDsaMb5Gi5`W%!%kWdUPYzB(kc2R>jk3GEm`4ISI?&%W%35!0lM=)nvc4)}NF5gJ48QFYIP0=rANB"
    "n`Pc)x}PHg#`T>my>tM5<~CDZbNG**dghCe+Na54?lA2ih$h|-"
    "hK7|CI4S?SUJ2LT4Sb6!AkUqU%N=)XvnMz?Gz+EAx$~v1IR15kzIslKhlaRxQY`m1pDTG$%4Jr~6`d?%aO=NWId`ueI&Zsp1ETQu=~%^Wd0KKj"
    "&YelFOcXSI2zG}%g<!Nq)De;AD@AoY?K4IE9dT^Oaft?pDM+*m^&0a2LHO62q~l7Z9>BqbhwZ)uol)j^b;RiJEK<Bic5qn6(2agqUIR_MD5fga"
    "cBu&(XpM^1<I1W@U`X0KV8zE|Tm&f6`XeEcI;jOjwB?Lh3&&yHI^@h?QLjFoUZ$PRz{iZ8*;lIn?8~MaDa}`pM0j~kPh<j~nHg^r4BjPqS%u7o"
    "p`u}Ug+1Q)r1X&?Zn$ulP7Whi?%<Y7Y2cWid*_tIr$gqc5jSoiK^7Nk5q%=mxW?i;XU1WC`mjr8hasssGI1d@QLLWrVKiri2Bm1e#4^Aei0ah}"
    "k1zfsA*&wEMQ^37QN8lK;ueKC1Tmcku3IT)^hZWTC{no7xq^*a3DwLx0+LpuJP071%7?s0O@J$KqFp9?CQedr%9tJ?(>oDuW?|ociH_P@7G0L3"
    "UuJ8~2wa4lUBP0m$cm)F2%Y~O@$^SF1Hd?{9;l<_GXb_Ev%A(6b#J*UBx=_c9nYu+Nn6IoXyJFuDu!AZ-"
    "^x?~8j_z^xH`I{oZ8zqhXPIJ{<RQ`DdVhJ(yO(<@^m}#3vC2Fb`_Fct{wxvZivL(;Iz|VJtOC&Zz!30vLADz(sT7huwDD+9@o6KTLeFWrmQIPx"
    "Q`TF=%@)YA@iyl&N~}LU*l{_2jFF+;=?i$;<=r-3J%hhdxd09P+$Z??i>>3mi6ifK6gY=IVpus>-*J9vaf#TV}%o-"
    "t<2F|Hxz`D*CX?Yen#|iXji@JLKy>Ncr_|LHBjEnn_jg8C+8=(q+Lx#`A?4lzfisx`EA6DfOz{V8kC=c59Q=??yhGa(zI#&{9G-"
    "iRl{jTy3G}YVk&T2a4?yVU#XQlV;17KpTA^`9&Tk_;cPQdI9v1H8kxih_(FkNHSO#Moa|<gvuA1s>2LY|`u79&w!%aRWA(Y+%XLQv8C$pBxbf1"
    "H8slGM+qUO1wy)xkJaW$|+*i78fl#G^Zr8MJ6eIe$+Ls@_LTg5vyT!ndp1r5@HM&aAOA($cYR2Cop*``-"
    "RZIovw8#d%8|&&ZsFLA2yYjL9TrnvtXDk;g{iElU`wAYPY>G&~>y8#<j!-"
    "l)%AF*Vews+OjOQ9eI^v?Ma%F&v#rF**UmZ#1n!#A;R4E>1dgYYB^^lTm@uR~$TlYLhe`aSOl*5yKhdVY;iWrtYc;S$IrHjbJ4H*}vGaC^mhjk"
    "0hk>HKU3P-"
    "(i5{PpVZz(%S$q8wJVrA=3hD`WgSlGd|g46S*#YLUtX#(8?)Twli+qUt*t8@~GZeH>Z!*t%D&hmTeQq9~&PkUATnE<GU=Xgi)xB}y0(c#N@RC~"
    "ROjn4Gk9kh{D2}@xH;RO~bmfR@DZ8CDs_!8WG+81sjsvXLJ6-"
    "K1)P=1J0M$6DAMq1805iJElI%bSnJ9ly;I0J8QBOWTgkw(U!W=fJ!{WAj`z_*A(UvaNR{k}Y;TdvVlFUBxxzK?F3^w%TK7EyycrVFlZi6j-"
    "R!c+?>>LPJtoN8qnq{k?@^%0cHEx~EIaTsU*g!6kM>vF@2b#t$W6o$r#3AuH-"
    "I)vJ9m|1Z>2K5g!#HuIo>Hrm=Pb8R0UK2k)p6Lg2_XJ}eNfRu^Z<^wt#bA%AGsRlUw#<^^U2?FTARjejis;FOQu1WzfTwC^Z0dyNc;kxtPIjKI"
    "$+#A@j>nAylRl9>LZaZw=uX=2%@=TY9VD6O3jd9CD-WMgr6>C~VAPDA`&iu89jl1qIvSOEdYeTL*+~q`xI+mz@3&NO@Xhep5B!SXc=#6nLt5yc"
    "8I`Okk}t~)?sk<tPXZ7jw4rU13NlQ?rPXnhN3u_IUv+3L#^w=1&uwA)=D5&_PWdOtrENI<@K-"
    "!~n@roIZ(E9`k@?)GMppxhUZlFe>2Ie#dS$l0=`U(*GwRo4W_Chk(t!OGuqSbDc9wbGJu?T9d4ExvC$2Hb_sy5lQVy)}Ct+r3R+=TBt7x1Wpa&"
    "VSn3)nao}0Q6ZD*dWQh5jRzqFdJotv3_)9UVtRV#<Sy~97O_mYU(F?cUO*<=P8-"
    "7$uEoJ`JUrjt3j(;4>p2`FzP4Sw*)<8HKSJH0#bMF7_sha1I7S<j4qwj5=Nni!QetFSl&A~+b$2j`CE^r$4~1q=}Ygmdx89RQjC*V6BEgVkw~#"
    ";4o?YxHA#XzYnl2@ps%V^{(0Xb}rR<t;?T9{m#h+=}{1RGPO{T{E~*xvgaqJQKy-xaYY5C`in?0~jBtJ~yG}cb36hm%Dnz<AWNKxdj>;Bh7+td"
    "+15<HaUDcJKHOc4)JW>G<GM~GI+Pvoo;v1K#u<Y$Yhb4nGf2nlaY^nSSZ1$%9kKN`cG%38<;C{$>_d?S*+?=rT`pNdi?dU2{REKz%4UQ!cFy9q"
    "EYk0hf;*k+0Sh4clH=F%#1O?oI2NCd7j1BSkWq)At$FtL3ZsKuhYTOsNNkA_L4&q2*Z6h(ZD-*GKwci+-"
    "`n^IPHCiK5C}y&ZzXuZtgS#Z|h33<WI(z3lur)pX7SeN8kQQuIb-OwswbLFH15}EMB>x>c`yIz3mMCqimJj{z=o1=gUOl;LX3ozr6`3m6PqHxn"
    "%$bqYE?D6#H_O5n7&2SIB)`?$gW&Q>0v6v_wTduwAF6!&x~cpqZi5)jf}YX4D(D%oBnK)On3hT9HR|9UN70EAB4U6n{)Ei&ST4azd~?dCy^C-"
    ";aU28C!9|u7YN(tq;lV$n*-"
    "T@gCn)GIap}HMugqo_G7#KI>v*`%1?v9JsPn4A|{=3dcNu?<MW17Udv)a59R9?FC*o6U>Z>L?hM2gE<UfXdlM3jTlG`lq}ZcsfnH*vF~Igy=CS"
    "{fGeBulECz2HX1f~hBtj#{kys`+AFStUuOK$F2jF4baB|$OroI-v{19a%#dT?Gh#p07+iFgJ*$~6LGRCsqyZxm0$E?2+V#4p-bo-"
    "T7xb{O;QXIJrdLo{UJtepZCQ^ydps5Agg(r$pmLd;=XMZyXl2^!v08RwFG>uDujBxbmgXd^D2O+wB0WMyZ`1>lAMJv<Vm?5Vg6i%IoVw9|SzaR"
    "ZI#(TcRECFc8T2R_%{DzN)0suM{BL)3b(4SQ!CFWoauJv!bJqR@I^u0T(Hgpn<cx8c8SJ)Rk;$vtyk_RM6zWo@G%)CI+}J2xyU`4&FK$9ZO3O%"
    "2CeqqMs9F~x*0eaijTmWHxMNmMs6S-C8N$HexD*6HKJ0j?)Wn#Xq-"
    "o^=Pt(p&;+^3E>z<3fVhbt5d;2Z`<9$px^+jUfkG~o5W5y@P&!;clv+1mHN(|L4QQkwenMkH(h-"
    "q~=&=OEa>la;6&unqeMv0Ck5nXFh?7P|UEHyJVDfwAU;X!q6M1DHroV{90-=`+BA(K+$a0}n#!Ix-Y-bpi9wS-"
    "8mUG3TLm=g=Z0LHZJjBv9Wf%5U@J?Dl5q&mxehVm*aHLTJyAdGR+GwosO3AtSb7nXL>i}!S$_ROn&hN-"
    "<0!)}mw{(Y{|I2p|oaV|<*GextD1KW-"
    "D89u7Q!@#f)y!2+S&t^_+V%+&kP6#YW1guhS;w=S9avSA(F*l<80BtSjGp`S@Pcc1X&zQR6S%EfsF0#18BDyV%w@dRdWKS3F{N;&u^s^qJdFJh"
    "GpFNbUGPdy>Ug&Jy45(jS^<6V0>^8tC+c;5&q5byCO5v1kDEb}2Mr%{l+xOL$dTJzM6}8sChN9mQ5^xVvjJlBqZtIFg(SAf{;T=g9a&@BrwG;j"
    "^(c{jrIwLKyGTOmNgMGniFQGu{S7ye?>+nYE*P25_`yK$E8BV6jYzj*|12CQpAXCJD=Me|cBHWpo9CUji*E@UDYJ$b8cKj&a=Zs5_GgFn_7@V="
    "Qez}0nx58dHEYH@gy6f(*5qnE=;#f(CKG~XaGkBNo&-UNX?LN``x+l0U%P%nZC}UO=Oa7ceHrs`(k}-YjInf*nz6-"
    "9Af|jmWb(Dc9T`JWl69VpkoUadfLAve9=IuLXDdJn_C+Hr`&R_pzHZvpmPINLe$HZ^@SLwZ9i}afI?Bw_=dxgRC%~!|&2*2~8klViBVzHqogcD"
    "oib(I^JJ2}pMM>nItW_Eb`ipRM8&zO&PH5@YTCH}LK@BSU`fePH62$7@&9=R>#1<AqO`yXrx;%0_rbtF7&LZfm1mEre{;Go7g;6c@-"
    "hu4&TpCEdF76oUOXJvS;mnj~uy<<VftKMVO^!&yKSX6GMFMaMi)MAE45*gr-JTrpx+yOWzYABf#GJfMhl!@eTUiAn$l}u}(xwv2be?u)995TG{"
    "C-Uq&leNz@C;aCOGei>yaN(c!HU_TmSqD!UQQ@h%9$$s|cQbmeSBPr)9=R<r!2WPtF>VM8%oSdzNi6s1dr0>F=H=dZSYoaIqMvq+-"
    "JeT9;o^m&yo=uw{p}q6swLgi{|dvd|4YmMEt<S&`1gwKyQ?$YsQylyVV9#zwQ~Z|4>+0R60UP-"
    "2yn79I)$v~Z~5*v$1L+pNBDr1i9OxDNH=W*rfj7Iheb#!e1~~2NCTR)P*C5Q`KNRzDt7eyJXexkCMVLkGVneW-HO4P?sjEG-ZJL5u!;I^&Zqoh"
    "N{V20;nE;2aTUsQx(8xYZp>nK_)3OWji0!cG9-k3D}B|qlyM8J>uaE<cV@j$^Hwaz-"
    "R0kgL`mTfALG_ssb8SEa{iWDZz;^hz6=Hb9iuzjl@Km7&F;~lyqE<V8EJCcu_E};vcKzv$UJ{3(t?1+%j2R#D?gVe3f@f*vY~O{vbPYjQ01|^e"
    "IIV8bretM@6tP#a;Lda9pTK(8upv-(y&sy+5d8B9ubj+vr^W1%VA;cQnq@+FFCoO@t@<KVFMtyStI2hA1{lHy@t1<TQTD-"
    "gO_w>HEj=9=n<mQ!RV<gujl8k&dZ#Mex>{F^C!_PEYGDv%(&Lq;9@=Jb%W-`t?GE-"
    "Qf;gtANizAm~z<*WH~JnZnACZbhHGOMKwIZ-p7%iwfsAahmw2qxNTIxblH-cqOs%}@#AXLAyr!zNTH7k&X^yn-"
    "6luNYHg<erLAQ{UvQfvc~y)6vyn0xnE{Ay;-tZFwy-@Org>RQyGC<66|^fjywXeMJ4(lk+m2S0Xo+-"
    "JCV0EvcWynd^{a9@n$;)K`9MW1N!eS{a3<7V0sYf2(R{Zkynah4mdcy%4wBEd0xq2#&2yjKBdMb`&K2rh5ts7Bh3N~qOX{pU`uQV_V6}ygIE*`"
    "*jD&V)FvvzT(TeXCT4)59^qt3Y?C(>cx;=+moGsaE&B^f3p_R@j@}u1`sF|@l4RvEhDGgTA30=$FbH<aoD<orE(7|>4@zdV5@SsH^u@U)L6W<j"
    "A%zN<s|AyTU9dKVQ#ARlyyWw=QJkN$J%aEIl3n?z=0rE`p^O?S5veM+MH8p9I?ihm&>3F(r1gNY&7eo5E%h2H(orj(j+OBh7FAsd(;`;OY?mIQ"
    "qMFHBHf{<O#^;KYRU(@`0<V;}WeYJi)MT0x6-4|irJ3!-})87^m-m6-"
    ")%N=aAFR9GkYSniD&Mn;$Bel4Z0EZ{GVCv%{^Pghwsw>pj`35`m@10k+1V-G<@T-"
    "h@qL@}}R~3`2SD+#HVWxnS3K!64_aq%CoSx7C4PbT;kZrdP#v1mINmnzShpyweQ<@1QSBjr9=t;Rpw2nIw9c7@%;B4x&^G3m$mLan-?;J1>-"
    "t>f>Z>rO*rx+k%oAv&2$=m$^)oR8qGI1A?$jCFZ(MzB@6i~(mrZOVnI|NI9B{JmvS@?Eze|yx(HxqfMnt1AXW)z^}oJ?T#n+q{GJ0S*5pgS^7&"
    "kn0XTA*d!G34j6)$W?HIT;Kn@4Z$C)-^0Z+62~*;+b(CIVh+g6%PPvWC>R-%j&5v0rceHZ-"
    "_V0VY^aU{Yw2pWl#6(TnWwLP1G4YNFdD}@1)Ej6d=InOaZ&)@Nd%iW2$~bYc%4L3LOSoznMpdJ-kITmlbm5Nkf;Dy=2!s)AMh{hZv9(p-"
    "u>K{?;lR6B!cxya92wE<{Gib2;)*jLRH%M%k|8j-"
    "a4~WFpBi3c;|vdU<Eh$`^oBW_v;0Bc@(jL~#aPD<u$pa~I+qck0$;!ut)zZlRhc{&gQG;pOl(3&ZD4L`m@PwV<Y(SvrCV_WJkIAiom|&r3nOtR"
    "ed=NC0lTysO%yb4qH}pP*&qicVCdcJk|YSm1ZG)R%%r`8CTiBLJ*FO^fi4=dD6RyJL#V)z=Oz;ttQzBHcLCU<2tXdDnUF)uLlR+0x9oGp2;Eyx"
    "0@a8{M0hnP!)Pq!ZRt*C<R^{gaRl^agJBoDpW19OpC8(=*Cc79tQJP6ISS+)M}x{qh@EX7J=UHM+*gk~5xg_Xi_85JF1Ejn5ZMPwXCcW;O8D!k"
    "!Bm)2zZfgY2eF4oKe+f8B|^p;?ZLEZupSmYSP8NB6md(|>LN+2%|G0Drtyj7&=Ogvo4Q&lt?BA8Th`o;%_9)sG2A-"
    ">gxX0evsdgoMfGJ241%R3nwG{YYQTPFsv+jmn*Pc#=+X<-"
    "Ppq7(B7hJ$z2OL>(H22zNWXeP7Bud^r;)nM@cain!!~pGM4Rq<xIdgmFmm@g9U&7$Tm4HX~IvS|!f)%k?Ik*-B<yCaZsfL-iy^AQDlKu93!;%?"
    "eR}otp<J-"
    "aVNinP3!bB&qCEQ#&><b!Dz|Y|ZV<wOyzI=&!@)(R0AzVV6H?{7oLpJ2uizamCVK3Tpcu+n22A)*OhG>*ineJ1_Q_AcvmUoAEn&z09hCc6PmUr"
    "XyN<X?5R$g)1ZAs$1^JjCb=OFrt>wOK)k1ggeZ%I-H%Yo3{NK83Y&}gSwk#0b-"
    "2Ywvigv86zm!6X4~o=ou>?_2!Z*<tjt9?X^)5)NbX5Nl<=BT2d{pw4&F3E08vnJ!rFXnk+rJ{9kiK5ijspNe2&P+ZoFh_U&*zAu_6Ef2|VT8QX"
    "o0mvBZq+69LyN;v@xT5`fmvb;u$Bbu6E>6X);HnRM?ul8jyxm3(PtQWkff6T^W*0c>D514L=XS@X6b2ZtUSpfa-"
    "NK@VTJ3Y>Mqu;C~n3d0>8$ERDdS~=fqE5hw(8a7jPJ{`CZ6}BB8D>8a@41s=uS<trlSz+<A?9B7-J}0sq2XT4I)MTk-"
    "_yczhf%TLo~T1jq<RVt?dHM4sJDjODnqtcS_f)4;Rc?9?UohMZt6dYq=@SL38U24dc8AS30y}?*JP-UO&cWI89eL`$Ea2`$%4#NuY^D9=JV%Ft"
    "Yn@0CO9i(BAl0N`rYzO;fS}B>=Q|{;?t_DxAF-L8M-5lZ+jqKBk^rB=QUBt9l6Ukj@x+9EHd|N0QiDUw-bPhLYY^-"
    "FauUGVhAJs9dV0fN*V_c=R3EsRok7Y@CKvIhs(u!@pXnH+9KTw#-"
    "Fx`FU+f0IV>&a#>GSd&W<p#Y>Q8Am!`Bc4;vw+kgnc|r}XU3c%$2U^2H**xOn;jJyW92_7|URpzCH>%Nvi(@Vm~x9!snx)Te*IL3VZP-Fm_A@v"
    "Bi-"
    "K{e=CDzk8LEK5TraQ(cvUr!l_$%>`MnVZYZ!q0bV;jz8h!Is||k=rUthEOQfyhDm>ygA5(P4756U1^XilP&CVZn0`5kPnXw*4@QvkuiDp_hWvR"
    "yIQ877vcJbjQGrZZ52#q^z`US`d*W&1<Mror^j%eC%v&crapjAYyob^77a$g^Xq9CH>!K><@h4r-"
    "{w4XEz391X}5ZMzTWAZ34IUWw+RA`hV{3M2HLkg!}aWFU5zjX4SJ2YdGBqO7#GQRzrjd<<t3uG^D7LrsH3OGXpNNEZ>_;iD&cTO?mnYnJbX4u?"
    "DH1%=bK9$XE=HV&nwM*&Lre-P4Qg<=AzCd=p|hW=d^dgeGAuHY~tt6LD<ngI8d&><-ISgT|-"
    "@N39Xp4`sQyBuybyy&s%AC6kkRT%kY;BAwJCASnn*4k@TfHjH%X7uxji64v}#}Qk@XIbZ~P6bNRIend4Ws6>LFs<5A>4!bV>^oetmpxH1eWIr>"
    "crzMT$KKWcQ-!p=b%sD<WLJr0U-32_!@-"
    "Rv)OXIBkrhx+VcF|;3?qZ(<Z(*rPd9J9y9pEfd>tlo%<a!NGvF2VJA>{D`xy(ueF;P)c7d%^GU=;w;zwVgC`-"
    "H|`<@4SC>e>qwtJ{pO7T%jou&d6o_{cmS-SH{R+;gfp{i9muXBH&i79-"
    "eB1JJEOj7j@99%+yf&wDbVw&0%PsWG7bUw7&l|$A0_X&aIsoL~ZVRPXX@x+TV%>O|y5%{c<Vfe67a!1uh6|Kxn28-yAx6$Y#li_q4KAv-"
    "*wl;dU7LbU2S0{?jdYTGCvA%*XR_=_*B;b`egV+H8!kGHuTs-fc~N8qzo<p4g{b6Din?^@RBHJmYeCCft{9Sy-"
    "+K4mY|M(c$!H7476>Hose*tU~pc#QIy>vO@Y}N&gqp{aj012^!!2m*y#?iIFTK(IXj{3Ox5*QJ-rCZ)?5PB(w+~?Q}1BQ1};vCw-"
    "C!=LYeC3Pq>!QY2TN+x1lv9e_?1&lz%Znlfu~>x%pES)l$U9>52%*Lur1T&ORuamR}D(v~*y7}Y<Rbl~KEA?WW%tP35xjB>dWS>Zn*b>L+891X"
    "Hj>uzVs0q#2(W@5hWZjcMHQ}ScDOVmqj@Q7Jl;PwPZmzSVN-"
    "+5`v@@V8DwPYqpW8~2FTu9Mh`Q4f$q#Jj2V3FDhcxY`2BAo4Zb(Z^(sV7mt!cENKdYk#my1wPH4#HnO1<%y>p>U|#JO=&?Rn`}dtS|YZe&NXaj"
    "U4Oiq3dg=>(6LRN1tZT((8?J=x>l$Uv~_CeupM~?S{wE^b<<L#VhN#c)LBYxM#58h5XEwpXGLzMD1rL0LeT{_@5&Tz{mXa+c{ppW5wPUa({d2V"
    "Qk+Ha;X0;wZy|rFjxFSilx_sjOWe<o*8R4sg_;6gdSi}tGL4N{g<cTJV&M5q%L$wOuu`OF2r*6?^^da@UCyTUjM}8vCp2iIT5q#FH@qv;k2b29"
    "Z&c2rxgDsfqZN7#Z~1IKA)R{>4lk=bNH?jTIS!$Up*og=>5`VWhLZMQV8h~ku8Mx9;ESR8TF0ks!KhYA&xbz&yNe!Go7qomMh(50aWg9^lv-"
    "s3$T1E!~CCTTUi0IB#>V2%AZ#3p)iI~JR{R4H;O~Ir>0#_>#m{hyQ`J;tyXknuWTuTs?9W+oluv{4P81qP3@9Xi~k(R=w@2;D)Fbs^`RfdL-"
    "l^tL$`OLxFch_%-H6&%Iyw)(m@^pFuyKi!LLhaeEP?Q-"
    "Zaf!{z`pm9rZ^lcsY0`bYaCk)RsUp!ZW@LRzY0u<vCH5ryz+!RhhRBX*?meuG8)uUw7K!IOkfKv27sodFg2HyzKhMs}^=#DPnls6r0(0B;EUMk"
    "8x;<mF?~pcn1de@`CQ;g@{A$Pw*5Vs(xYMH~goU+oP|aFSX}C`0y3qbh7y3z&P?WXVq;*+4@e*t8cSws4&f1Mjde|-"
    "y@Z^`fZ7@ZUBX&aJ&*4@yk0UToRnLYy||ZufQOw?S9hX9+Z+QIAt<UieXBuO1GZiZ-yR#!HF=~qQ4<fMKtv9mGKm&7>E~<q@CSOqDa|<^jm@+C"
    "sV0!vi7_PPXCif%}h9c!Ib)6z>f0mda1fbIO<IozX4yj1Uxp=Q?cHTj+@xL{lRZ$_Qrm=$@RDm_r<mz1JO_vln7fV+`|!Ph^!ao;e59YxX?YX8"
    "3gL#oo<HR!wl4`48buN*QZ`Y0yTTuwo~dHCr6bux8*v8<mKsr1h3#p^!|9Tn!_ZklR_h5+;l&wEHo!ND5Ega#@)U3xY+*8jOE(yFYn(dlx6EH5"
    "@Np}$tTdo?06MUylX-xQ>5t`Mti2#ou1HOny%zY5Y;+Eh0z}kfy)WCL6(yE%gve|@&GA-"
    "dx`wVw{q_=h!Rg{Ms_~g+N3h!?hB_g+S;uFVIG5q9^=mRLMF{-7z?tYJtHXKAvw`b1nw~#`l~V{2VT-jOAki0nJLlL``yVs<Pjc^hPT%3gg)$l"
    "wijt;TnksVH@)4x{^750`8#@->VeJ(onIbx-"
    "y>oXSy+p(A;hq6q}|ikYtAD^0FA(sDXk}imfcs`V;XN?Q+<0+>f3Qpe=PHbmhc_yy%`tu<VfEb=e91@x4*<cdUpE3ZcA-"
    "{9c%s4EtgdfG8%>9q>d)euvqTfTvgw8tNQJ-vLpg2bGmb(4dxW?ZM_QjM_gjR&P+NKbog4nfv~j)EKEVVzD(Kr)}uQ`{Fe4ircz$6#;o;r(~dh"
    "D1ZL}wam`h@y;~NTv3M@!z}C`=NT23x>s8Q7r_;mD$~Wx{i$`bhoN?RUTBsEWi}{5wy|%u@PSZn{F%yIy$%THcuAWGgmMU~q;^^QqBm(LtURp{"
    "6z0X7vZ};k{?Jn2j)Y)9AlG5-iy3&m=r~j|q(hQcThClzLVeY@(q(lzSvPc3^?OIpLjC9_4958#@-"
    "S$jn@^);tpJI}yqVKd^$izI>haocF0R_{Ai6JzVyZ+iS>7AQ7%8nBe(sFcbDVEajY&r^2?p&MQzkSWE3G+Ab2$!|zz1rXC=Ry-KEj_i4naU-"
    "2rfJ7RZ<i-iYSmB1C#+_GtQyS?7Zw&k{Xx>-c)PyN>Xoyrudt6b^Djqar-$Qq@i^Nj&FxpZq-"
    "5o3Pswnnv^{<?>n~^c8o|guSnapJ4c7I|gDk1r?obb>Ki%@rPmUd|^z=>DC>y`M#pjm?K@rLoc+(%|(ao5Yd+01Pd+ihR*lQ*U+;KA$ZXAODdh"
    "&iphG52m)$A1Z^KaYCt*zF}{jV?0oLN}qMhs86U0wh7$azlFOce~$V$Faf`t`?;<o!J`g!y7torp}X6xQDcF#sw`KFDzv_Z#sU@V{cv9*-"
    "fN0XAyDWVf9$%L~c!7*Pwl&`LcsEBRqKTe|q*5>}JQ5D)P{HvMx_d0JHh!`9HCU%u^l-"
    "Tj{ikx=7*=kI0yUf!)WU^5^MRu+K;Q@%1Whn(=TfZ%i;552FyO}N-"
    "geG5eOMdIrhpWTETx7Esh6ZJ)1#@nG{{%Hc?Z?D7E(NYAl(h!!eg!%^G^*#R8(CMuQygdgIN5bfv1e$4Xm*ai8{G=f3RriUATDmRk+hFl)!N`P"
    "Ef6nCzYV*<v$G3ZM!#5AFAxCx(AdOz4VKhR=jDvjX>-Eyhzk9-%4`2;mpLWr99c8A8mOtEkQM-!sncue?u&kGY-"
    "L2wgNaG!(72J>`h_C!|**!!)Q$%Zo?v=uiOy`6y>|1?-"
    "*`Fp3&VQU6#oh5Rt$4mU1H=N8BIoUCh78vj!5&maFFtjEFzzb_;jNi<x@V>jU3o+p%bmS-"
    "P*@=G=IbnLk;%6fDg9W?`*`{Qwe+^b+r3=&ZP7yd#CoXLk;x!AA~5i*sT$pSvz`I{F{~Yk&SQQ6i;GbaEPb2VDnwADg4vQDTd*s`*9x;^dK8H2"
    "%U!+`V?skEk>-JcR=0_Rfgz6N^Q#-FoO*D1<RS6}G*nsz-Q-"
    "^nPJVubUkZaMzbVU}W*kGAhRVlfyI?lCr^%?xFh3RH5ecL*0<y&6*j_ls!p>1bNg`~Hc;+o$vOU5apxNi;W8sLkevu}Bym%bQTf?AX#HL};r_?"
    "hT(c{E{lwQb@vBUnFFTAK?WJJjSa3YC#kB!JTP$XWRw_~(F^G%U0!i7yQ_0F~4C6B6$F|NWp1t7=XB08NLEhv9+Co`jRuE-"
    "p^zSg_E<U*Vxq6z7FtousEl78FtLHP~x07*O}AW4Tw_@0+~)xXrI{^cOqEY04(9gkdvn0C*sB5|?Mt>+bS#8bY}*ICV|{3Z}Gkj0~B(nOw?0~e"
    "nmu!H7!z(?31^_|$tMSS3C7=7s$(pJhfEH{rec|{4?)NV8Ng(#a@5O*NUap>y84q3$=%afwrg&fwma?n#MA>Fmu_6p?`w$(9Q8*JUpxb@n>6g-"
    "y4Y};xvr2X;w`k1cut(4e5{6BL%I*b"
)

NEIGHBOURS = ((1, 0), (-1, 0), (0, 1), (0, -1))
POINT_MAPS = (lambda r, c: (r, c), lambda r, c: (-r, c), lambda r, c: (r, -c), lambda r, c: (-r, -c),
              lambda r, c: (c, r), lambda r, c: (-c, r), lambda r, c: (c, -r), lambda r, c: (-c, -r))


def unpack(text):
    return [int(t) for t in zlib.decompress(base64.b85decode(text)).split()]


def canon(sites):
    """Canonical representative of a finite non-empty set of sites modulo translations and the 8 point
    maps: the lexicographically least sorted tuple among the 8 images, each translated so that its
    least row and least column are 0."""
    best = None
    for g in POINT_MAPS:
        img = [g(r, c) for (r, c) in sites]
        r0 = min(r for r, _ in img)
        c0 = min(c for _, c in img)
        key = tuple(sorted((r - r0, c - c0) for (r, c) in img))
        if best is None or key < best:
            best = key
    return best


def require(condition, message):
    """An explicit check: stop with a non-zero exit status if it fails."""
    if not condition:
        raise SystemExit("CERTIFICATE REJECTED: " + message)


def decode():
    """The certificate in explicit form: [(maskB, f_B), ...] and [(window, maskA, maskT, a), ...]."""
    f = unpack(F_DATA)
    require(len(f) % 2 == 0, "F_DATA: pairs (difference, f)")
    eqs, mask = [], 0
    for k in range(0, len(f), 2):
        require(f[k] > 0, "F_DATA: differences must be > 0")
        mask += f[k]
        eqs.append((mask, f[k + 1]))
    g = unpack(G_DATA)
    rows, k = [], 0
    while k < len(g):
        require(k + 3 <= len(g), "G_DATA: group header")
        j, maskT, count = g[k], g[k + 1], g[k + 2]
        k += 3
        require(count > 0 and k + 2 * count <= len(g), "G_DATA: group length")
        maskA = 0
        for _ in range(count):
            require(g[k] >= 0, "G_DATA: differences must be >= 0")
            maskA += g[k]
            rows.append((j, maskA, maskT, A_UNIT * g[k + 1]))
            k += 2
    return eqs, rows


def expand():
    """The linear form s of (4): a dictionary  class -> integer coefficient s_c of u[class]."""
    total = {}

    def add(sites, value):                      # add value * u[sites];  u[empty set] = 0 contributes nothing
        if sites:
            key = canon(sites)
            total[key] = total.get(key, 0) + value

    require(type(P) is int and type(Q) is int and P > 0 and Q > 0, "P, Q must be positive integers")
    require(P < 2 * Q, "P/Q must be below the upper endpoint 2")
    require(type(A_UNIT) is int and A_UNIT > 0, "A_UNIT must be a positive integer")
    for site in list(S) + list(EXTRA):
        require(len(site) == 2 and all(type(v) is int for v in site), "sites are pairs of integers")
    block = [tuple(s) for s in S]
    require(len(set(block)) == len(block) and len(block) > 0, "the sites of S must be distinct")
    n = len(block)
    eqs, rows = decode()

    # --- stationarity part: f_B * H_B ------------------------------------------------------------
    for mask, fB in eqs:
        require(0 < mask < (1 << n), "F_DATA: the sets B must be non-empty subsets of S")
        B = [block[i] for i in range(n) if mask >> i & 1]
        Bset = set(B)
        for x in B:
            add(Bset - {x}, Q * fB)             # Q (u[B - x] - u[B])
            add(Bset, -Q * fB)
            for dr, dc in NEIGHBOURS:
                y = (x[0] + dr, x[1] + dc)
                if y not in Bset:
                    add(Bset | {y}, P * fB)     # P (u[B + y] - u[B])
                    add(Bset, -P * fB)

    # --- positivity part: a_k * g_{A_k,T_k},  a_k > 0 --------------------------------------------
    windows = []
    for extra in EXTRA:
        require(tuple(extra) not in set(block), "extra site must lie outside S")
        windows.append(block + [tuple(extra)])
    for j, maskA, maskT, a in rows:
        require(0 <= j < len(windows), "window index")
        require(a > 0, "a_k must be > 0")
        require(maskA >= 0 and maskT > 0 and maskA & maskT == 0 and (maskA | maskT) < (1 << (n + 1)),
                "A and T: disjoint subsets of the window, T non-empty")
        window = windows[j]
        A = [window[i] for i in range(n + 1) if maskA >> i & 1]
        T = [window[i] for i in range(n + 1) if maskT >> i & 1]
        for sub in range(1 << len(T)):          # R runs over the subsets of T
            R = [T[i] for i in range(len(T)) if sub >> i & 1]
            sign = 1 if len(R) % 2 == 1 else -1  # (-1)^(|R|+1)
            add(A + R, sign * a)
    return total


def gamma_of(total):
    """Gamma of (4): s_single + sum of s_c |c| over the other classes c with s_c > 0."""
    single = canon([(0, 0)])
    gamma = total.get(single, 0)
    for key, value in total.items():
        if key != single and value > 0:
            gamma += value * len(key)           # len(key) = |c|, the number of sites
    return gamma


def verify():
    require(gamma_of(expand()) < 0, "Gamma must be < 0")
    return True


def enclosure():
    """Return (lo, hi), exact rationals with lo <= lambda_c(Z^2) <= hi."""
    require(verify() is True, "verification did not complete")
    return Fraction(P, Q), Fraction(2)          # hi: lambda_c(Z^2) <= lambda_c(Z) <= 2 (Holley-Liggett)


if len(sys.argv) > 1 and sys.argv[1] == "--dump":          # the certificate in readable form
    eqs_, rows_ = decode()
    print(json.dumps({"P": P, "Q": Q, "S": S, "EXTRA": EXTRA, "f": eqs_, "g": rows_}))
    raise SystemExit(0)


lo, hi = enclosure()
print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
