# read_bedmethyl says once that positions count from 1

    Code
      res <- read_bedmethyl(tmp)
    Message
      ! `read_bedmethyl()` now returns pos counted from 1.
      i Earlier versions counted from 0. If your script adds 1 to pos, remove that step.
      This message is displayed once per session.

