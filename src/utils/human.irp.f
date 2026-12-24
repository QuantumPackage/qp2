BEGIN_PROVIDER [ double precision, human_t0 ]
  implicit none
  BEGIN_DOC
  ! Wall-clock origin for per-iteration JSON histories.
  !
  ! This provider is independent of human-facing output. It is initialized
  ! on first use, and elapsed times are wall_time() - human_t0.
  END_DOC
  call wall_time(human_t0)
END_PROVIDER
