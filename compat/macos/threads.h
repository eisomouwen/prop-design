/* xfoil-c only uses C11's one-time initialization API. */
#pragma once
#include <pthread.h>
typedef pthread_once_t once_flag;
#define ONCE_FLAG_INIT PTHREAD_ONCE_INIT
#define call_once(flag, fn) ((void)pthread_once((flag), (fn)))
