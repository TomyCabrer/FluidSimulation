function ref = sg6043Reference()
%sg6043Reference Published SG6043 airfoil polar for comparison.
%   REF = sg6043Reference() returns a struct with column vectors REF.alpha
%   (deg), REF.cl and REF.cd, plus REF.source, REF.reynolds and REF.notes.
%
%   Data: XFOIL viscous-panel polar (Ncrit = 9, free transition, Mach 0) for the
%   Selig/Giguere SG6043 low-Reynolds airfoil at Re = 200,000, as tabulated on
%   AirfoilTools.com (polar xf-sg6043-il-200000), consistent with the UIUC
%   airfoil database geometry (m-selig.ae.illinois.edu/ads/coord/sg6043.dat).
%
%   These are PREDICTED (XFOIL) coefficients, not raw wind-tunnel data; XFOIL
%   over-predicts Cl_max and delays stall versus the UIUC Low-Speed Airfoil
%   Tests. Zero-lift angle ~ -4.5 deg, lift-curve slope ~ 0.13/deg, best L/D
%   ~ 98 near alpha = 5.5 deg, effective stall ~ 12-13 deg. Use as a reference
%   trend, not a validation target for the teaching-grade solver here.

    % alpha (deg)   cl        cd
    data = [
        -5    -0.0745   0.0610
        -4     0.0715   0.0451
        -3     0.2272   0.0256
        -2     0.3922   0.0194
        -1     0.5354   0.0164
         0     0.6574   0.0137
         1     0.8033   0.0131
         2     0.9245   0.0128
         3     1.0465   0.0125
         4     1.1510   0.0125
         5     1.2460   0.0128
         5.5   1.2878   0.0131
         6     1.3269   0.0137
         7     1.3838   0.0156
         8     1.4139   0.0188
         9     1.4430   0.0230
        10     1.4742   0.0280
        10.5   1.4921   0.0307
        11     1.5071   0.0337
        11.5   1.5226   0.0369
        12     1.5392   0.0401
        12.5   1.5554   0.0435
        13     1.5702   0.0473
        13.5   1.5854   0.0513
        14     1.5953   0.0555
        14.5   1.6074   0.0602
        15     1.6133   0.0653
        15.5   1.6234   0.0706
        16     1.6200   0.0773
        16.75  1.6277   0.0867
        17.5   1.5998   0.1012
    ];

    ref.alpha    = data(:,1);
    ref.cl       = data(:,2);
    ref.cd       = data(:,3);
    ref.source   = 'XFOIL Ncrit=9 polar, AirfoilTools.com xf-sg6043-il-200000 (UIUC SG6043)';
    ref.reynolds = 'Re = 200,000';
    ref.notes    = ['Predicted (XFOIL) coefficients; over-predicts Cl_max and ' ...
                    'delays stall vs UIUC wind tunnel. alpha0 ~ -4.5 deg, ' ...
                    'best L/D ~ 98 at alpha ~ 5.5 deg, effective stall ~ 12-13 deg.'];
end
