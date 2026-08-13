dnl Additions for configuring pysam adjustments for builtin htslib

AC_ARG_ENABLE([pysam-dynamic-libs],
  [AS_HELP_STRING([--enable-pysam-dynamic-libs], [include pysam/dynamic_libs.c in the library])])

AS_IF([test "$enable_pysam_dynamic_libs" = yes && test "$libcurl" = enabled],
  [CPPFLAGS="$CPPFLAGS -DDYNAMIC_NETWORK_LIBS"
   EXTRA_LIBHTS_OBJS="$EXTRA_LIBHTS_OBJS pysam/dynamic_libs.o"
   # Omit libraries that we will load dynamically at runtime
   LIBCURL_LIBS=
   CRYPTO_LIBS=])

AC_CONFIG_COMMANDS([pysam-mkdir], [AS_MKDIR_P([pysam])])
