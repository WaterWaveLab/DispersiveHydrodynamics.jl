# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Integrable modulation" begin
    for T in (Float32,Float64,Double64,BigFloat)
        @testset "$T" begin
            o,z = one(T),zero(T)
            tol = 512eps(T)
            for x in (z,eps(T),o/4,o/2,1-eps(T),o)
                w = kdv_whitham_speeds(z,x,o)
                @test w.m == x
                @test w.V1 <= w.V2+tol
                @test w.V2 <= w.V3+tol
                @test kdv_cnoidal_profile(z,x,o,z,z) ≈ 1+x
                n = nls_whitham_speeds(-o,-x,x,o)
                @test all(isfinite,(n.V1,n.V2,n.V3,n.V4))
                @test n.V1 ≈ -n.V4 atol=tol
                @test n.V2 ≈ -n.V3 atol=tol
                @test n.V1 <= n.V2+tol && n.V2 <= n.V3+tol
            end
            @test_throws DomainError kdv_whitham_speeds(o,z,o)
            @test_throws DomainError nls_whitham_speeds(z,o,z,o)
            sol = kdv_riemann_solve(o,z)
            @test sol isa KdVRiemannSolution{T}
            @test (sol.s_minus,sol.s_plus,sol.k_minus,sol.a_plus) == (-6,4,2,2)
            for ξ in (-6o,-2o,z,3o,4o)
                v = kdv_riemann_evaluate(sol,ξ,o)
                @test v.envelope_min-tol <= v.u <= v.envelope_max+tol
                @test v.envelope_min-tol <= v.mean_u <= v.envelope_max+tol
                @test kdv_whitham_speeds(v.r1,v.r2,v.r3).V2 ≈ ξ atol=tol
            end
            @test kdv_riemann_evaluate(kdv_riemann_solve(z,o),2o,o).u ≈ o/3
            @test kdv_riemann_solve(o,o).wave_type === :constant
            neg = kdv_riemann_solve(o,z;model=KdVModel{T}(3o,-2o,4o))
            @test (neg.s_minus,neg.s_plus,neg.k_minus,neg.a_plus) == (5,10,1,-2)
            @test kdv_riemann_evaluate(neg,6o,o).region === :dsw
            @test_throws DomainError kdv_riemann_evaluate(sol,o,-o)

            for (l,u,r,v,reg) in ((o,-5o,o,z,:dry_vacuum),(o,-o,o,z,:rw_rw),
                                   (4o,z,o,z,:rw_dsw),(o,z,4o,z,:dsw_rw),
                                   (o,2o,o,z,:dsw_dsw),(o,6o,o,z,:periodic),
                                   (o,z,o,z,:constant),(4o,2o,o,z,:dsw2),
                                   (o,2o,4o,z,:dsw1))
                cls = nls_riemann_classify(l,u,r,v)
                s = nls_riemann_solve(l,u,r,v)
                @test s isa NLSRiemannSolution{T}
                @test cls.regime === reg === s.regime
                @test issorted((s.wave1_speeds...,s.wave2_speeds...))
                for pair in (s.wave1_speeds,s.wave2_speeds)
                    for ξ in (pair[1],sum(pair)/2,pair[2])
                        x = nls_riemann_evaluate(s,ξ,o)
                        @test x.rho isa T
                        @test x.rho_min-tol <= x.rho <= x.rho_max+tol
                        @test x.rho_min >= 0
                    end
                end
            end
            s = nls_riemann_solve(4o,z,o,z)
            @test (s.rho_middle,s.u_middle) == (9o/4,o)
            @test s.wave2_speeds == (3o/2,7o/2)
            @test nls_riemann_evaluate(s,z,o).rho == s.rho_middle
            @test nls_riemann_evaluate(s,last(s.wave2_speeds),o).u ≈ z atol=tol
            @test nls_riemann_evaluate(nls_riemann_solve(o,z,o,4o),2o,o).vacuum
            scaled = nls_riemann_solve(o,z,o/4,z;model=DefocusingNLSModel{T}(o,8o))
            @test (scaled.rho_middle,scaled.u_middle) == (9o/16,o)
            @test scaled.wave2_speeds == (3o,7o)
            @test nls_riemann_evaluate(scaled,5o,o).rho ≈ nls_riemann_evaluate(s,5o,2o).rho/4
            for p in (3o,4o)
                s = nls_riemann_solve(p^2,z,o,z)
                @test s.has_vacuum && s.cavitation_in_dsw
                @test nls_riemann_evaluate(s,s.vacuum_xi,o).vacuum
            end
            @test nls_riemann_evaluate(nls_riemann_solve(o,6o,o,z),3o,o).region === :periodic
            @test_throws DomainError nls_riemann_solve(-o,z,o,z)

            g = GardnerModel{T}(-o,z)
            s = gardner_riemann_solve(3o/2,o/2;model=g)
            @test s.edge_speeds == T[-13.5,16.5]
            @test gardner_riemann_solve(z,o).kink_speed == o
            @test gardner_riemann_evaluate(gardner_riemann_solve(z,o),o,o).u == o/2
            for (sgn,regimes) in ((-o,(:rarefaction_kink,:kink,:cnoidal_kink)),
                                   (o,(:double_bore,:contact,:contact_rarefaction)))
                m = ModifiedKdVModel{T}(sgn,o)
                for (j,right) in enumerate((o/2,o,2o))
                    for dir in (-o,o)
                        u,v = dir,-dir*right
                        s = gardner_riemann_solve(u,v;model=m)
                        @test s.sector.regime === regimes[j]
                        @test issorted(s.edge_speeds)
                        # A kink reaches its asymptote only exponentially.
                        far = 100o-log(eps(T))
                        @test gardner_riemann_evaluate(s,-far,o).u ≈ u atol=tol
                        @test gardner_riemann_evaluate(s,far,o).u ≈ v atol=tol
                        for ξ in range(first(s.edge_speeds),last(s.edge_speeds);length=13)
                            w = gardner_riemann_evaluate(s,ξ,o)
                            @test w.envelope_min-tol <= w.u <= w.envelope_max+tol
                            @test 0 <= w.m <= 1
                        end
                    end
                end
            end
            mk = ModifiedKdVModel{T}(o,o)
            @test gardner_riemann_solve(o,-o;model=mk).edge_speeds == T[-6,6]
            # A moving background distinguishes the nonlinear speed from
            # the amplitude, while the dispersion rescales only k.
            model = BenjaminOnoModel{T}(3o,2o)
            s = benjamin_ono_dsw(5o,2o;model)
            @test (s.s_minus,s.s_plus,s.k_minus,s.a_plus) == (6o,15o,9o/4,12o)
            @test group_speed(model,s.k_minus,5o) == s.s_minus
            @test solitary_amplitude(model,s.s_plus,2o) == s.a_plus
            @test benjamin_ono_evaluate(s,15o,o).u == 14o
            @test benjamin_ono_evaluate(s,9o,o).k == 3o/2
            for d in (o,-o,2o)
                model = BenjaminOnoModel{T}(2o,d)
                s = benjamin_ono_dsw(o,z;model)
                @test (s.s_minus,s.s_plus,s.k_minus,s.a_plus) == (z,2o,1/abs(d),4sign(d))
                @test group_speed(model,s.k_minus,d>0 ? o : z) ≈ (d>0 ? z : 2o) atol=tol
                @test solitary_amplitude(model,d>0 ? 2o : z,d>0 ? z : o) == s.a_plus
                @test benjamin_ono_evaluate(s,d>0 ? 2o : z,o).k == z
                @test benjamin_ono_evaluate(s,o,o).k ≈ s.k_minus/2
            end
        end
    end
end
