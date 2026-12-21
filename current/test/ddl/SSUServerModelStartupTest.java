package test.ddl;

import java.lang.reflect.Constructor;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicReference;

/** Verifies failure and interrupted joins for the model load that precedes server readiness. */
public final class SSUServerModelStartupTest{
	public static void main(String[] args) throws Exception{
		RuntimeException modelError=new IllegalArgumentException("Model read failed");
		Thread failed=loader(()->{throw modelError;});
		failed.start();
		try{
			((AutoCloseable)failed).close();
			throw new AssertionError("Model failure was lost");
		}catch(IllegalStateException e){
			if(e.getCause()!=modelError){throw new AssertionError("Wrong worker cause",e);}
		}

		CountDownLatch release=new CountDownLatch(1);
		Thread held=loader(()->{
			try{release.await();}
			catch(InterruptedException e){throw new AssertionError(e);}
		});
		AtomicReference<Throwable> error=new AtomicReference<>();
		Thread caller=new Thread(()->{
			try{
				((AutoCloseable)held).close();
				throw new AssertionError("Interrupted startup returned normally");
			}catch(IllegalStateException e){
				if(!(e.getCause() instanceof InterruptedException) || !Thread.currentThread().isInterrupted() || held.isAlive()){
					error.set(new AssertionError("Interrupted startup did not join and preserve interruption",e));
				}
			}catch(Throwable t){error.set(t);}
		});
		held.start();
		caller.start();
		try{
			awaitJoin(caller);
			caller.interrupt();
			// The caller clears the interrupt on its first join and waits again before returning.
			long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(5);
			while(caller.isInterrupted() && caller.isAlive() && System.nanoTime()<deadline){Thread.sleep(1);}
			awaitJoin(caller);
		}finally{
			release.countDown();
			caller.join(5000);
			held.join(5000);
		}
		if(caller.isAlive() || held.isAlive() || error.get()!=null){throw new AssertionError("Startup join failed",error.get());}
	}

	private static Thread loader(Runnable task) throws Exception{
		Constructor<?> constructor=Class.forName("ddl.SSUServer$ModelLoader").getDeclaredConstructor(Runnable.class);
		constructor.setAccessible(true);
		return (Thread)constructor.newInstance(task);
	}

	private static void awaitJoin(Thread caller) throws InterruptedException{
		long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(5);
		while(caller.isAlive() && caller.getState()!=Thread.State.WAITING && System.nanoTime()<deadline){Thread.sleep(1);}
		if(caller.getState()!=Thread.State.WAITING){throw new AssertionError("Caller did not wait for the loader");}
	}
}
