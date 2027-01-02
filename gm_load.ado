*! gm_load 0.6.1 02jan2027
program define gm_load
    version 16.0
    // Compile the Mata engine once per session, or again after an update.
    capture mata: st_local("loaded", strofreal(gm_engine_version()))
    if !_rc & "`loaded'" == "601" exit
    capture mata: mata drop gm_*()
    quietly findfile gm_engine.mata
    run `"`r(fn)'"'
end
