% Induction Machine Examples
try
    run('../examples/im/ex_im1/ex_im1_harmonic.m')
catch
    disp(['An error has been found in ', 'ex_im1_harmonic.m'])
    exit(1)
end

try
    run('../examples/im/ex_im1/ex_im1_transient.m')
catch
    disp(['An error has been found in ', 'ex_im1_transient.m'])
    exit(1)
end

exit(0);