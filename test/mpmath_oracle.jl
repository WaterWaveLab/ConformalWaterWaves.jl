# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module MpmathOracle

# Keep compilation of the one-shot test assertions inexpensive. The
# solver and all other test groups retain their own optimisation levels.
Base.Experimental.@optlevel 0

using Test
using ConformalWaterWaves
using DoubleFloats: Double64
using GenericFFT
using WaterWaveBase: PeriodicBoxDomain

# The independent Python calculation used mpmath at 93 decimal digits.
# Keep its 65 significant digits as text until the working type is known.
# Parsing through MPFR avoids rounding a Double64 input through Float64.
decimal(T, s) = T(parse(BigFloat, s))

# An absolute tolerance is needed at zeros. The floor accounts for the
# decimal rounding of the references, independently of the working type.
roundoff(T) = max(64eps(T), T(1e-62))

# Every type exercises the forward maps, waves, dispersion and integrals.
# Set CWW_ORACLE_EXTENDED=1 to repeat the physical inversions, bed solve,
# both solitary solves and Floquet time integrations in every type.
const EXTENDED = get(ENV, "CWW_ORACLE_EXTENDED", "0") == "1"

# Evaluate the forward map and the complex velocity at a known label.
# This isolates the spectral continuation from physical point location.
function at_label(p, u, h, D, α, s)
    kb = isnothing(h) ? p.k : p.k_bed
    X, Y, A, B = ConformalWaterWaves.eval_conformal_map(u.y, h, p.k, kb, D, α, s)
    _, P, G, _, _ = ConformalWaterWaves.eval_potential_derivatives(u.φ, nothing, p.k, kb, D, α, s)
    return X, Y, complex(P, -G) / complex(A, B)
end

# Crapper (1957), pp. 536–538, in the zero-area frame. The independent
# calculation integrates the exact map and samples Bernoulli pressure.
const CAPILLARY = [
    (
        A = "0.20000000000000000000000000000000000000000000000000000000000000000",
        c = "0.96076892283052280089952201860612222478045538122948558591584183548",
        H_over_lambda = "0.26525823848649222628147293895419060339076607623409408124611224010",
        min_x_alpha = "0.44444444444444444444444444444444444444444444444444444444444444444",
        kinetic = "1.0069207223044209097636677510511227192939645510817646862099181386",
        capillary = "1.0471975511965977461542144610931676280657231331250352736583148641",
        momentum = "2.0960726317789926457398609151723597051675162114894137126201477090",
    ),
    (
        A = "0.35000000000000000000000000000000000000000000000000000000000000000",
        c = "0.88415903194160711001076494913118916730851650922234585823389351638",
        H_over_lambda = "0.50784483265789964689786272073280936033787693227723995041990719472",
        min_x_alpha = "0.18182076444184706292968401230509492617754726016834278942541050803",
        kinetic = "3.1256653156611373155346320883903200670189288118707389813950044865",
        capillary = "3.5085593168296266366876245192181342752287475913249045066158925361",
        momentum = "7.0703690235391204052576813833017238116938204610277060023845485722",
    ),
    (
        A = "0.41421356237309504880168872420969807856967187537694807317667973799",
        c = "0.84089641525371454303112547623321489504003426235678451081322608597",
        H_over_lambda = "0.63661977236758134307553505349005744813783858296182579499066937624",
        min_x_alpha = "0.0",
        kinetic = "4.4428829381583662470158809900606936986146216893756902230853956070",
        capillary = "5.2051611382742920342129504271247632576698091600023376084418040586",
        momentum = "10.567016002364247037239808803431984524474041791312229634589548516",
    ),
    (
        A = "0.43000000000000000000000000000000000000000000000000000000000000000",
        c = "0.82940108055025197401232051360374483381517005173361751230022649376",
        H_over_lambda = "0.67168814162203405109184167096239652238810106900646568972147670662",
        min_x_alpha = "-0.056602458855330637288291822123641274019981185391951910751670548660",
        kinetic = "4.8115408602351500713238630352342598959704910844559473012818344085",
        capillary = "5.7011947652926293195116453104490745507354348859718519572888455907",
        momentum = "11.602446567933129548456879674735232339339150736879715009805003554",
    ),
    (
        A = "0.44000000000000000000000000000000000000000000000000000000000000000",
        c = "0.82195086054956895075072119996078966808006216132534848752506666371",
        H_over_lambda = "0.69472395794081297359433388773716586602343496156548449850172253359",
        min_x_alpha = "-0.095434933232552280171327790375409423028470647518266565885613504661",
        kinetic = "5.0551713780954107336213755023727053410232549433538103262102681985",
        capillary = "6.0338525568946822516504737996320610950453571003871080053645761217",
        momentum = "12.300422374922621589404787144188198724646118001340037732818450669",
    ),
]

# The first point lies in the upper water segment of a vertical line
# with three intersections. The second is beneath the crest.
const BULB = [
    (
        alpha = "1.4896559874413962646886345599708748469180341184417011116339629190",
        s = "-0.00047592110082940824959354826759633095165397145032050391660904010694",
        X = "0.12363867648696663283647107984639247633399604238995692285995429525",
        Y = "-2.9270147163991993009327104232247681009206684503682890753133689993",
        u = "0.87567427690928553953040353981671741183294302756556613767398727699",
        v = "-0.93189856926791135484764303321195501346088000834844703008340251196",
        p = "-0.091334999843468145680168465960401646037026807714185127265003795727",
    ),
    (
        alpha = "3.1415926535897932384626433832795028841971693993751058209749445923",
        s = "-0.33333333333333333333333333333333333333333333333333333333333333333",
        X = "3.1415926535897932384626433832795028841971693993751058209749445923",
        Y = "-0.77849019881006059473425207916143592976482410046671921085288193826",
        u = "0.59736628174517237668469971077883198678569500678368983976804557773",
        v = "2.0155504025460359609156892614998829086450350860934690761755646301e-95",
        p = "0.31703300228070589760542677292064987185309877364891752509218291328",
    ),
]

function contact()
    A = ConformalWaterWaves.crapper_contact_parameter(BigFloat)
    ref_A = BigFloat("0.45467001645201088234780506045208179482771649892921685176226683889")
    ref_H = BigFloat("0.72976422578772918687666438103076149729944999267560901371880580215")
    @test abs(A - ref_A) < big"1e-62"
    @test abs(4A / (π * (1 - A^2)) - ref_H) < big"1e-62"
end

function capillary(T)
    # The domain requires positive gravity. The residual gravity here is
    # smaller than the last digit of the tabulation in all three types.
    p = ConformalEuler(length = 2T(π), points = 256,
                       depth = T(Inf), gravity = T(1e-90), density = one(T), tension = one(T))
    ref(s) = decimal(T, s)
    tol = roundoff(T)
    bulb_parameter = ref("0.43")
    for row in CAPILLARY
        u, c, info = crapper_wave(p; parameter = ref(row.A))
        q = ConformalWaterWaves.physical_integrals(p, u, zero(T))
        @test c ≈ ref(row.c) rtol = tol
        @test info.steepness ≈ ref(row.H_over_lambda) rtol = tol
        @test info.min_x_alpha ≈ ref(row.min_x_alpha) atol = tol
        @test q.kinetic_energy ≈ ref(row.kinetic) rtol = tol
        @test q.potential_energy ≈ ref(row.capillary) rtol = tol
        @test q.momentum ≈ ref(row.momentum) rtol = tol
        @test abs(q.excess_volume) < 8tol

        if info.parameter == bulb_parameter
            # The retained spectrum limits the accuracy of pointwise
            # derivatives before it limits the quadratic integrals.
            vtol = max(16tol, T(1e-41))
            ptol = max(256tol, T(1e-38))
            for b in BULB
                X, Y, W = at_label(p, u, nothing, T(Inf), ref(b.alpha), ref(b.s))
                @test X ≈ ref(b.X) atol = vtol
                @test Y ≈ ref(b.Y) atol = vtol
                @test real(W) ≈ ref(b.u) atol = vtol
                @test -imag(W) ≈ ref(b.v) atol = vtol
                @test c*real(W) - abs2(W)/2 ≈ ref(b.p) atol = ptol
            end
            if T === Float64 || EXTENDED
                # Inverting physical points must recover the same bulb,
                # including its nonzero off-centre pressure.
                pts = [(ref(b.X), ref(b.Y)) for b in BULB]
                samples = subsurface_kinematics(p, u, pts)
                for (s, b) in zip(samples, BULB)
                    @test s.velocity[1] ≈ ref(b.u) atol = vtol
                    @test s.velocity[2] ≈ ref(b.v) atol = vtol
                    @test s.total_pressure ≈ ref(b.p) atol = ptol
                end
            end
        end
    end
end

# Airy waves with the shear convention of Choi (2009) and the
# upper electric domain of Gao et al. (2023), equation (3.5).
# Each depth has two signed lab frequencies per real branch.
# The last entry is the positive growth rate above the neutral field.
const DISPERSION = [
    (
        depth = "Inf",
        airy_plus = "4.0837915882179883837833696356268994731646817329038899308696633323",
        airy_minus = "-4.0837915882179883837833696356268994731646817329038899308696633323",
        shear_plus = "3.9384729011540663922295281154291852267391815966380012121181758317",
        shear_minus = "-4.2634729011540663922295281154291852267391815966380012121181758317",
        positive_plus = "29.928249332004531808403240450254319994068777754189034361283584021",
        positive_minus = "-39.692749332004531808403240450254319994068777754189034361283584021",
        negative_plus = "39.692749332004531808403240450254319994068777754189034361283584021",
        negative_minus = "-29.928249332004531808403240450254319994068777754189034361283584021",
        growth = "26.911235034915218439644989574562015737562495832431379532126008853",
    ),
    (
        depth = "0.70000000000000000000000000000000000000000000000000000000000000000",
        airy_plus = "3.7218083771553419370704061736584369674196286518622689948788080082",
        airy_minus = "-3.7218083771553419370704061736584369674196286518622689948788080082",
        shear_plus = "3.6358514386987185476298264770064620610326157359122830024532385465",
        shear_minus = "-3.8337855901026148702376450980176510442430323456442148220820729120",
        positive_plus = "29.928249332004531808403240450254319994068777754189034361283584021",
        positive_minus = "-39.692749332004531808403240450254319994068777754189034361283584021",
        negative_plus = "39.692749332004531808403240450254319994068777754189034361283584021",
        negative_minus = "-29.928249332004531808403240450254319994068777754189034361283584021",
        growth = "26.911235034915218439644989574562015737562495832431379532126008853",
    ),
    (
        depth = "0.0020000000000000000000000000000000000000000000000000000000000000000",
        airy_plus = "0.23812346421098426801347638900644705724390133758357732794935979860",
        airy_minus = "-0.23812346421098426801347638900644705724390133758357732794935979860",
        shear_plus = "0.44935188248103308461021814791461026998974336960147727828424793987",
        shear_minus = "-0.026901872655078519821624631309508434336632596509039226357638831072",
        positive_plus = "21.917798437327431110343692319433279276920837706718287108056244309",
        positive_minus = "-31.223238598710427097509316697849318218779443176868262257052963750",
        negative_plus = "31.223238598710427097509316697849318218779443176868262257052963750",
        negative_minus = "-21.917798437327431110343692319433279276920837706718287108056244309",
        growth = "21.327579612573861109110720057004740248996600938112628011134185463",
    ),
]

const BOXES = [
    (
        L = "0.010000000000000000000000000000000000000000000000000000000000000000",
        index = 1,
        k = "628.31853071795864769252867665590057683943387987502116419498891846",
        chi_c = "0.060852034129007955072789561906068500448019730598140301444185368581",
    ),
    (
        L = "0.050000000000000000000000000000000000000000000000000000000000000000",
        index = 3,
        k = "376.99111843077518861551720599354034610366032792501269851699335108",
        chi_c = "0.053165193722540700978529734142941003112097695689165543663467132031",
    ),
    (
        L = "0.20000000000000000000000000000000000000000000000000000000000000000",
        index = 12,
        k = "376.99111843077518861551720599354034610366032792501269851699335108",
        chi_c = "0.053165193722540700978529734142941003112097695689165543663467132031",
    ),
    (
        L = "0.11915428168920254812823903717499494442071899815505428780880474283",
        index = 7,
        k = "369.12057650583501438853809414643341267549553061965194739644392614",
        chi_c = "0.053153363016840242071949485557086411425271356409229880425087925364",
    ),
]

function dispersion(T)
    ref(s) = decimal(T, s)
    g, σ, ρ = T(981)/100, T(72)/1000, T(1000)
    k₀ = ref("369.12057650583501438853809414643341267549553061965194739644392614")
    χ₀ = ref("0.053153363016840242071949485557086411425271356409229880425087925364")
    χ = ref("0.042522690413472193657559588445669129140217085127383904340070340291")
    χ_unstable = ref("0.058468699318524266279144434112795052567798492050152868467596717900")
    tol = roundoff(T)
    for row in DISPERSION
        dom = PeriodicBoxDomain(2T(π), 32; depth = ref(row.depth), gravity = g, density = ρ)
        airy = ConformalEuler(dom; tension = σ)
        shear = ConformalEuler(dom; tension = σ, current = T(1)/8, vorticity = T(3)/4)
        neutral = ElectrohydrodynamicConformalEuler(dom; tension = σ, chi = χ₀)
        unstable = ElectrohydrodynamicConformalEuler(dom; tension = σ, chi = χ_unstable)
        @test critical_electric_field(neutral, k₀) ≈ sqrt(ρ*χ₀) rtol = tol
        # At a double root it is the squared frequency that is well conditioned.
        @test abs2(dispersion_frequency(neutral, k₀)) < tol*g*k₀

        # The two public models separate electricity from shear. At one
        # wavenumber the squared electric frequency divided by the
        # Dirichlet–Neumann symbol gives the equivalent restoring gravity.
        field = ElectrohydrodynamicConformalEuler(dom; tension = σ, chi = χ)
        k = T(1333)/4
        ωₑ = dispersion_frequency(field, k)
        g_eff = ωₑ^2 / (k*tanh(k*dom.depth))
        effective = PeriodicBoxDomain(2T(π), 32; depth = dom.depth, gravity = g_eff, density = ρ)
        combined = ConformalEuler(effective; current = -T(13)/1000, vorticity = T(11)/10)
        for (dir, a, s, pos, neg) in (
            (1, row.airy_plus, row.shear_plus, row.positive_plus, row.negative_plus),
            (-1, row.airy_minus, row.shear_minus, row.positive_minus, row.negative_minus),
        )
            @test dispersion_frequency(airy, T(17)/10; direction = dir) ≈ ref(a) rtol = tol
            @test dispersion_frequency(shear, T(17)/10; direction = dir) ≈ ref(s) rtol = tol
            @test dispersion_frequency(combined, k; direction = dir) ≈ ref(pos) rtol = tol
            @test dispersion_frequency(combined, -k; direction = dir) ≈ ref(neg) rtol = tol
            ω = dispersion_frequency(unstable, k₀; direction = dir)
            @test ω ≈ dir*im*ref(row.growth) rtol = tol
        end
    end

    for box in BOXES
        p = ElectrohydrodynamicConformalEuler(length = ref(box.L), points = 64,
                depth = T(Inf), gravity = g, density = ρ, tension = σ)
        fields = [critical_electric_field(p, k) for k in p.k[2:end]]
        i = argmin(fields)
        @test i == box.index
        @test p.k[i+1] ≈ ref(box.k) rtol = tol
        @test critical_electric_field(p) ≈ sqrt(ρ*ref(box.chi_c)) rtol = tol
        @test critical_electric_field(p) == fields[i]
    end
end

# The map z(w) = w + im + c₁ exp(iw) + c₂ exp(2iw) sends the line
# Im w = -1 to the bed. Its horizontal derivative there exceeds 0.74.
# Invert that curve to supply depth and slope at fixed physical x.
function bed_data(x, m, b₁, b₂)
    α = x
    for _ in 1:12
        s, c = sincos(α)
        δ = (α - x + b₁*c + b₂*(c^2 - s^2)) / (1 - b₁*s - 4b₂*s*c)
        α -= δ
        abs(δ) < 2eps(x) && break
    end
    s, c = sincos(α)
    h = 1 - m - b₁*s - 2b₂*s*c
    hₓ = -(b₁*c + 2b₂*(c^2 - s^2)) / (1 - b₁*s - 4b₂*s*c)
    return h, hₓ
end

# Interior velocities at s = -1/2 and total pressures at the bed.
# The reference continues the Eulerian potential time derivative
# from the surface with a homogeneous Neumann condition at the bed.
const STRIP_POINTS = [
    (
        label = 0,
        X = "0.093131669112595578227548906226093167843723514965405516212672848743",
        Y = "-0.45000000000000000000000000000000000000000000000000000000000000000",
        u = "-0.018540214093765940462085352578300681673384169641315167912441660104",
        v = "0.15409793529319867541993172569682913184420791490952591713452275997",
        x_b = "0.18262183412766831168671577345985657804209303945351685623954998333",
        p_bed = "9.8889197074421834484070972966098149350065023555776696593608476946",
    ),
    (
        label = 1,
        X = "1.0665805674683050829143860394926875870100124196707384360149816122",
        Y = "-0.36934560865164568149993762222074812586992935012423122326259523891",
        u = "-0.32759254217463357236216462880739787967558226197938610388928762769",
        v = "0.085137996318167913158848271846338272530157811407153238397796416534",
        x_b = "1.0646179072711253997252680732173458389549664971462752285372185775",
        p_bed = "8.5406861280961110178920868320992550075951911257614636972081181675",
    ),
    (
        label = 3,
        X = "3.1028266210463785649423002264804629663085908262836994962616110961",
        Y = "-0.45000000000000000000000000000000000000000000000000000000000000000",
        u = "-0.0018105446495212266223152885226287662793485907440415437597097540222",
        v = "-0.15630761972152363631241897253194331299421566273435048460813483727",
        x_b = "3.1067519414407379313205361590311464624186826713326259112171371654",
        p_bed = "9.8887263527776859306379238935401763073514857824257372908956598145",
    ),
]

function strip_case(T)
    ref(s) = decimal(T, s)
    m, c₁, c₂, a = T(1)/20, T(1)/25, T(1)/100, T(3)/10
    b₁, b₂ = c₁*exp(one(T)), c₂*exp(T(2))
    bed(x) = first(bed_data(x, m, b₁, b₂))
    slope(x) = last(bed_data(x, m, b₁, b₂))
    dom = PeriodicBoxDomain(2T(π), 96; depth = one(T), gravity = T(981)/100, density = one(T))
    p = VariableBedConformalEuler(dom, bed; bed_x = slope, tension = T(3)/50,
                                   bed_rtol = max(8eps(T), T(1e-32)))
    y = zeros(Complex{T}, length(p.k))
    φ = zero(y)
    y[1], y[2], y[3] = m, -im*c₁/2, -im*c₂/2
    φ[2] = a*cosh(one(T))/2
    u = (; y, φ)
    # The exact bed depth has the opposite sine signs from its elevation.
    h = Complex{T}[1-m, im*b₁/2, im*b₂/2]
    for r in STRIP_POINTS
        α = T(π)*r.label/3
        X, Y, W = at_label(p, u, h, one(T), α, -one(T)/2)
        @test X ≈ ref(r.X) atol = roundoff(T)
        @test Y ≈ ref(r.Y) atol = roundoff(T)
        @test real(W) ≈ ref(r.u) atol = roundoff(T)
        @test -imag(W) ≈ ref(r.v) atol = roundoff(T)
    end
    T !== Float64 && !EXTENDED && return

    g = ConformalWaterWaves.evaluate_geometry(p, u)
    tol = max(roundoff(T), T(1e-27))
    @test abs(g.D - 1) < tol
    α = (0:(p.M-1)) .* (2T(π)/p.M)
    @test maximum(abs, g.x .- α .- c₁*cos.(α) .- c₂*cos.(2α)) < tol
    @test maximum(abs, g.y .- m .- c₁*sin.(α) .- c₂*sin.(2α)) < tol
    @test maximum(abs, g.x_b .- α .- b₁*cos.(α) .- b₂*cos.(2α)) < tol
    @test maximum(abs, g.h .- (1-m) .+ b₁*sin.(α) .+ b₂*sin.(2α)) < tol
    @test maximum(abs, g.G .- a*sinh(one(T))*cos.(α)) < tol

    q = ConformalWaterWaves.physical_integrals(p, u, zero(T))
    excess = ref("0.30850439858251769601703158023804718322816203501863539161973955896")
    volume = ref("6.3489769167836501222137313840342895186403538208424100253186431925")
    kinetic = ref("0.25636765528997719771175126476647615493890066271198464427019104147")
    gravity = ref("0.10047001801739374164197841298330846993835599569365550921827131303")
    capillary = ref("0.00018852668032279398526579650853344517748518946597950433593887898735")
    momentum = ref("0.044304041237295872085320746117403269175484225075604194848279367569")
    @test q.excess_volume ≈ excess rtol = tol
    @test q.volume ≈ volume rtol = tol
    @test q.kinetic_energy ≈ kinetic rtol = tol
    @test q.potential_energy ≈ gravity + capillary rtol = tol
    @test q.momentum ≈ momentum rtol = tol

    points = [(ref(r.X), ref(r.Y)) for r in STRIP_POINTS]
    samples = subsurface_velocity(p, u, points)
    xb, _, pressure = bed_pressure(p, u)
    for (v, r) in zip(samples, STRIP_POINTS)
        j = 1 + r.label * (p.N ÷ 6)
        @test v[1] ≈ ref(r.u) atol = tol
        @test v[2] ≈ ref(r.v) atol = tol
        @test xb[j] ≈ ref(r.x_b) atol = tol
        @test pressure[j] ≈ ref(r.p_bed) atol = tol
    end
end

# Choi (2009), equations (2.20)–(2.21), with Ω = dU/dY.
# The mean m cancels the physical area, so a change of frame leaves
# impulse invariant and adds U₀ M_Ω to the excess Hamiltonian.
function vortical(T)
    ref(s) = decimal(T, s)
    d = ref("1.0101021757560499029461039920808819923417554949202120057471419400")
    m = ref("-0.010102175756049902946103992080881992341755494920212005747141939950")
    impulse = ref("0.090909247521101002340101113188225900441181068092508461418842368510")
    H = ref("0.27369935385255473424864494899917440689693862559216733704488416171")
    H_lab = ref("0.29188120335677493471666517163681958698517483921066902932865263541")
    dom = PeriodicBoxDomain(2T(π), 128; depth = d, gravity = T(981)/100, density = one(T))
    for (U, energy) in ((zero(T), H), (T(1)/5, H_lab))
        p = ConformalEuler(dom; vorticity = T(7)/10, tension = T(1)/25, current = U)
        # The positive Fourier coefficients of a cosine and a sine
        # are respectively half and -i/2 times their amplitudes.
        y = zeros(Complex{T}, length(p.k))
        φ = zero(y)
        y[1], y[2], y[3] = m, T(6)/100, -im*T(1)/80
        φ[2], φ[3], φ[4] = -im*T(9)/100, -T(43)/2000, -im*T(1)/200
        q = ConformalWaterWaves.physical_integrals(p, (; y, φ), zero(T))
        @test abs(q.excess_volume) < roundoff(T)
        @test q.momentum ≈ impulse rtol = roundoff(T)
        @test q.kinetic_energy + q.potential_energy ≈ energy rtol = roundoff(T)
    end
end

# Clamond and Dutykh (2013) and Dutykh and Clamond (2014), pp. 88–89.
# These are solutions for the literal Froude numbers below. The
# reference grids retained 4100 and 41472 positive modes respectively.
const SOLITARY = [
    (
        F_input = "1.066365888477383",
        crest = "0.13821893872457342395925560737675371701402870842848030311204181663",
        mass = "0.89822143289450937423800282100040882981863107285356839680678608312",
        circulation = "0.87688485495406295983389321523835589510989742287420064499175789399",
        impulse = "0.95783269633798154148311177016446651087022357135319571488165984792",
        potential = "0.041059560449543235483053047004035584422726684976591150831364188494",
        kinetic = "0.043160008398844305301724326546653811283889226287967602395057731393",
    ),
    (
        F_input = "1.274236297977903",
        crest = "0.68196566738691454752212528602449786092091370084670761963921637709",
        mass = "2.0163417965863488223684565543744176980839555957046594190242022346",
        circulation = "1.7801379287974128960470738698553682754625375201099383238787988808",
        impulse = "2.5692959063403030560722731218920179290301697635925287526499443686",
        potential = "0.41918276917283331345225383076004698812620891132974664598163881991",
        kinetic = "0.50278686991199073495068611888073629350637417758290334286167115742",
    ),
]

function solitary(T)
    ref(s) = decimal(T, s)
    # The longer box resolves the slower tail of the smaller wave.
    # The steeper crest needs a much finer mesh.
    grids = ((SOLITARY[1], 120, 512), (SOLITARY[2], 64, 4096))
    # The steep BigFloat solve alone takes over a minute.
    cases = T === BigFloat && !EXTENDED ? (first(grids),) : grids
    for (row, L, N) in cases
        c = ref(row.F_input)
        p = ConformalEuler(length = T(L), points = N, depth = one(T),
                           gravity = one(T), density = one(T))
        tol = T === Float64 ? T(5e-17) : T(1e-20)
        u, c_E, info = solitary_wave(p; froude = c, center = zero(T), tol)
        @test info.residual < tol
        @test info.amplitude ≈ ref(row.crest) atol = T(5e-13)
        q = ConformalWaterWaves.physical_integrals(p, u, zero(T))
        # Restore the still-tail frame. The change in impulse involves
        # the whole water column, including the excess mass M.
        ΔU = c - c_E
        M = q.excess_volume
        C = L * ΔU
        I = q.momentum + ΔU*q.volume
        P = q.potential_energy
        K = q.kinetic_energy + ΔU*q.momentum + ΔU^2*q.volume/2
        @test M ≈ ref(row.mass) atol = T(6e-13)
        @test C ≈ ref(row.circulation) atol = T(6e-13)
        @test I ≈ ref(row.impulse) atol = T(6e-13)
        @test P ≈ ref(row.potential) atol = T(2e-13)
        @test K ≈ ref(row.kinetic) atol = T(2e-13)
        @test I ≈ c*M atol = T(1e-13)
        @test P ≈ (c^2 - 1)*M/3 atol = T(1e-13)
        @test K ≈ c*(I - C)/2 atol = T(1e-13)
    end
end

# Benjamin and Ursell (1954), equations (2.13)–(2.15). In forcing
# time the coefficient is p - 2q cos(2t). The tabulated even and odd
# eigenvalues come from independent parity-separated Fourier recurrences.
const MATHIEU = [
    (
        q = "0.050000000000000000000000000000000000000000000000000000000000000000",
        a1 = "1.0496855429005402553671818139909572024103799080607747602618504829",
        b1 = "0.94968944896403484147359052610864152710051268055824891320525341946",
        a2 = "4.0010413219015641790488658989583649486234280046549709368838110915",
        b2 = "3.9997916689271713008181944493560620315636494892966741122172332465",
    ),
    (
        q = "0.20000000000000000000000000000000000000000000000000000000000000000",
        a1 = "1.1948740592044615569187460313662162601291009691481304501454649416",
        b1 = "0.79512386808386328695413986810722069775088791471395372964301869853",
        a2 = "4.0165791529694669931077614105728551000572511482919287047966816430",
        b2 = "3.9966672451382044612880184957825763115652161131952639851772365347",
    ),
    (
        q = "0.50000000000000000000000000000000000000000000000000000000000000000",
        a1 = "1.4667668425160557743082384900988768856725602724737063748010038354",
        b1 = "0.47065435493383911157049233010115720090503229648412209548168671983",
        a2 = "4.1009005955604806264404898243315612940601493768294915624856972746",
        b2 = "3.9791892157513571845862972663100262385896773463208063614100515971",
    ),
]

function monodromy(p::T, q::T, δ = zero(T)) where {T}
    model = FaradayConformalEuler(length = 2T(π), points = 8, depth = T(Inf),
        gravity = p, density = one(T), amplitude = -2q, frequency = 2,
        damping = δ, nonlinear = false)
    # Cancel the leading fourth-order error in the time integration.
    coarse = faraday_floquet(model, one(T); steps = 256).monodromy
    fine = faraday_floquet(model, one(T); steps = 512).monodromy
    return fine + (fine - coarse)/15
end

function mathieu(T)
    ref(s) = decimal(T, s)
    for row in MATHIEU
        q = ref(row.q)
        # An even solution has zero derivative at both ends of the
        # period. An odd one has zero displacement. Inspect the full
        # corresponding column to distinguish even and odd boundaries.
        for (p, column, sign) in ((row.a1, 1, -1), (row.b1, 2, -1),
                                  (row.a2, 1, 1), (row.b2, 2, 1))
            x = ref(p)
            M = monodromy(x, q)
            @test abs(M[column, column] - sign) < T(1e-12)
            @test abs(M[3-column, column]) < T(1e-12)
            left = monodromy(x - T(1e-9), q)
            right = monodromy(x + T(1e-9), q)
            @test left[3-column, column]*right[3-column, column] < 0
        end
    end

    # Equal losses in the two first-order equations already factor out
    # exp(-δt). The model therefore takes p = p_d - δ² as gravity.
    δ = T(1)/10
    p = ref("0.98499280311119170821733331522217164112950908943720510017316509484")
    q = ref("0.20037403187664708255377902175843175503303893499361961618966351728")
    # The determinant of I+M vanishes at the subharmonic threshold.
    function subharmonic(x, y)
        M = monodromy(x, y, δ)
        return (1 + M[1,1])*(1 + M[2,2]) - M[1,2]*M[2,1]
    end
    @test abs(subharmonic(p, q)) < T(1e-12)
    @test subharmonic(p, q - T(1e-9)) > 0
    @test subharmonic(p, q + T(1e-9)) < 0
    @test subharmonic(p - T(1e-4), q) > 0
    @test subharmonic(p + T(1e-4), q) > 0
end

setprecision(BigFloat, 256) do
    @testset "Contact" contact()
    for T in DataType[Float64, Double64, BigFloat]
        @testset "Crapper $T" capillary(T)
        @testset "Dispersion $T" dispersion(T)
        @testset "Finite strip $T" strip_case(T)
        @testset "Vorticity $T" vortical(T)
        @testset "Babenko $T" solitary(T)
        if T === Float64 || EXTENDED
            @testset "Mathieu $T" mathieu(T)
        end
    end
end

end # module
