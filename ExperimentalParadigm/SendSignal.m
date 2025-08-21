function SendSignal(onof)
    
     ioObj = io64;
     %address = hex2dec('EC00');%standard LPT1 output port address
     address = hex2dec('DFB8');
     
     status = io64(ioObj);
     io64(ioObj, address, onof); 

end


