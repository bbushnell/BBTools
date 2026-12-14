package var;

import java.util.ArrayList;

import shared.KillSwitch;
import stream.ConcurrentGenericReadInputStream;
import stream.RTextInputStream;
import stream.Read;
import structures.ListNum;

/** Consumes mapped-read batches for the three legacy varlet generators. */
abstract class VarletReadWorker extends Thread {

	VarletReadWorker(RTextInputStream stream, ConcurrentGenericReadInputStream cris){
		this.stream=stream;
		this.cris=cris;
	}

	@Override
	public final void run(){
		try{
			if(cris==null){
				for(ArrayList<Read> reads=stream.nextList(); reads!=null && !reads.isEmpty(); reads=stream.nextList()){
					processReads(reads);
				}
			}else{
				for(ListNum<Read> batch=cris.nextList(); batch!=null; batch=cris.nextList()){
					try{
						if(batch.isEmpty()){break;}
						if(failure==null){processReads(batch.list);}
					}catch(OutOfMemoryError e){
						KillSwitch.memKill(e);
					}catch(RuntimeException | Error e){
						// Continue returning borrowed lists so a sole consumer cannot strand the producer.
						failure=e;
					}finally{cris.returnList(batch);}
				}
			}
			if(failure==null){flush();}
		}catch(OutOfMemoryError e){
			KillSwitch.memKill(e);
		}catch(RuntimeException | Error e){failure=e;}
	}

	abstract void processReads(ArrayList<Read> reads);
	void flush(){}

	private final RTextInputStream stream;
	private final ConcurrentGenericReadInputStream cris;
	Throwable failure;
}
