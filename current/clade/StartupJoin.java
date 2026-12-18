package clade;

import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.FutureTask;

/** Waits for the startup work already launched before rethrowing a failure. */
final class StartupJoin {

	<T> FutureTask<T> start(String name, Callable<T> work){
		if(failure!=null){return null;}
		try{
			FutureTask<T> task=new FutureTask<>(work);
			new Thread(task, name).start();
			return task;
		}catch(RuntimeException | Error cause){
			record(cause);
			return null;
		}
	}

	<T> T await(FutureTask<T> task){
		if(task==null){return null;}
		for(;;){
			try{
				return task.get();
			}catch(InterruptedException cause){
				interrupted=true;
				record(cause);
			}catch(ExecutionException failure){
				record(failure.getCause());
				return null;
			}
		}
	}

	void record(Throwable cause){
		if(failure==null){failure=cause;}
		else if(failure!=cause){failure.addSuppressed(cause);}
	}

	void finish(){
		if(Thread.currentThread().isInterrupted() && !interrupted){
			interrupted=true;
			record(new InterruptedException("Interrupted before startup completed"));
		}
		if(interrupted){Thread.currentThread().interrupt();}
		if(failure instanceof Error){throw (Error)failure;}
		if(failure instanceof RuntimeException){throw (RuntimeException)failure;}
		if(failure!=null){throw new IllegalStateException("QuickClade startup was interrupted", failure);}
	}

	private Throwable failure;
	private boolean interrupted;
}
