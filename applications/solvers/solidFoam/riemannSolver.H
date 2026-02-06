// Acoustic Riemann solver
tC = 0.5*(t_M+t_P) + (0.5*S_lm & (lm_P - lm_M));
lmC = 0.5*(lm_M+lm_P) + (0.5*S_t & (t_P - t_M));


// Compute boundary values
lm_b.correctBoundaryConditions();
t_b.correctBoundaryConditions();


if (Pstream::parRun())
{
    op.decomposeTensor(P, Px, Py, Pz);
    n = mech.spatialNormal(F);
}


forAll(mesh.boundary(), patchi)
{
    // Riemann solver for inter-processor boundaries
    if (mesh.boundary()[patchi].coupled())
    {
        tmp<vectorField> tmp_lm_nei = lm.boundaryField()[patchi].patchNeighbourField();
        const vectorField& lm_nei = tmp_lm_nei();

        tmp<tensorField> tmp_P_nei = P.boundaryField()[patchi].patchNeighbourField();
        const tensorField& P_nei = tmp_P_nei();

        tmp<vectorField> tmp_Px_nei = Px.boundaryField()[patchi].patchNeighbourField();
        const vectorField& Px_nei = tmp_Px_nei();

        tmp<vectorField> tmp_Py_nei = Py.boundaryField()[patchi].patchNeighbourField();
        const vectorField& Py_nei = tmp_Py_nei();


        tmp<vectorField> tmp_Pz_nei = Pz.boundaryField()[patchi].patchNeighbourField();
        const vectorField& Pz_nei = tmp_Pz_nei();

        tmp<tensorField> tmp_lmGrad_nei = lmGrad.boundaryField()[patchi].patchNeighbourField();
        const tensorField& lmGrad_nei = tmp_lmGrad_nei();

        tmp<tensorField> tmp_PxGrad_nei = PxGrad.boundaryField()[patchi].patchNeighbourField();
        const tensorField& PxGrad_nei = tmp_PxGrad_nei();

        tmp<tensorField> tmp_PyGrad_nei = PyGrad.boundaryField()[patchi].patchNeighbourField();
        const tensorField& PyGrad_nei = tmp_PyGrad_nei();

        tmp<tensorField> tmp_PzGrad_nei = PzGrad.boundaryField()[patchi].patchNeighbourField();
        const tensorField& PzGrad_nei = tmp_PzGrad_nei();

        tmp<vectorField> tmp_C_nei = C.boundaryField()[patchi].patchNeighbourField();
        const vectorField& C_nei = tmp_C_nei();

        tmp<scalarField> tmp_Up_nei = Up.boundaryField()[patchi].patchNeighbourField();
        const scalarField& Up_nei = tmp_Up_nei();

        tmp<scalarField> tmp_Us_nei = Us.boundaryField()[patchi].patchNeighbourField();
        const scalarField& Us_nei = tmp_Us_nei();

        forAll(mesh.boundary()[patchi], facei)
        {
            const label& bCell =
                mesh.boundaryMesh()[patchi].faceCells()[facei];

            const vector& Cf_ = mesh.Cf().boundaryField()[patchi][facei];

            // const vector& lm_M_(lm[bCell]);
            const vector& lm_M_ = 
                lm[bCell] + (lmGrad[bCell] & (Cf_ - C[bCell]));

            // const vector& lm_P_(lm[bCell]);
            const vector& lm_P_ =
                lm_nei[facei] + (lmGrad_nei[facei] & (Cf_ - C_nei[facei]));

            grad.reconstruct( lm[bCell], lmGrad[bCell], lm_M_, lm_P_);

            const vector& Px_M_ =
                Px[bCell] + (PxGrad[bCell] & (Cf_ - C[bCell]));

            const vector& Px_P_ =
                    Px_nei[facei] + (PxGrad_nei[facei] & (Cf_ - C_nei[facei]));

            const vector& Py_M_ =
                Py[bCell] + (PyGrad[bCell] & (Cf_ - C[bCell]));

            const vector& Py_P_ =
                Py_nei[facei] + (PyGrad_nei[facei] & (Cf_ - C_nei[facei]));

            const vector& Pz_M_ =
                Pz[bCell] + (PzGrad[bCell] & (Cf_ - C[bCell]));

            const vector& Pz_P_ =
                Pz_nei[facei] + (PzGrad_nei[facei] & (Cf_ - C_nei[facei]));

            const tensor& P_M_ = tensor(Px_M_, Py_M_, Pz_M_);
            const tensor& P_P_ = tensor(Px_P_, Py_P_, Pz_P_);

            const scalar Up_ = (Up[bCell] + Up_nei[facei])/2.0;
            const scalar Us_ = (Us[bCell] + Us_nei[facei])/2.0;

            const vector& N_ = N.boundaryField()[patchi][facei];
            const vector& n_ = n.boundaryField()[patchi][facei];
            const tensor S_lm_ = (Up_*n_*n_) + (Us_*(I-(n_*n_)));
            const tensor S_t_ = ((n_*n_)/Up_) + ((I-(n_*n_))/Us_);

            tC.boundaryFieldRef()[patchi][facei] =
                0.5*((P_M_ + P_P_) & N_) + (0.5*S_lm_ & (lm_P_ - lm_M_));

            lmC.boundaryFieldRef()[patchi][facei] =
                0.5*(lm_M_ + lm_P_) + 0.5*(S_t_ & ((P_P_ - P_M_) & N_));
        }
    }

//     // Apply boundary conditions
    else
    {
        forAll(mesh.boundary()[patchi], facei)
        {
            lmC.boundaryFieldRef()[patchi][facei] =
                lm_b.boundaryField()[patchi][facei];

            tC.boundaryFieldRef()[patchi][facei] =
                t_b.boundaryField()[patchi][facei];
        }
    }
}
