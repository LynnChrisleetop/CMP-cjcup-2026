import time,json,jax,numpy as np
start=time.monotonic(); ds=jax.devices();assert any(d.platform=='gpu' for d in ds),str(ds)
x=jax.numpy.arange(4096,dtype=jax.numpy.float32).reshape(64,64)/4096
y=jax.jit(lambda a:jax.numpy.matmul(a,a.T,precision=jax.lax.Precision.HIGHEST))(x);y.block_until_ready();ref=np.asarray(x)@np.asarray(x).T
print('error',float(np.max(np.abs(np.asarray(y)-ref))));assert np.allclose(np.asarray(y),ref,rtol=1e-4,atol=1e-4)
print(json.dumps({'devices':[str(d) for d in ds],'shape':list(y.shape),'seconds':time.monotonic()-start,'max_abs_error':float(np.max(np.abs(np.asarray(y)-ref)))}))
