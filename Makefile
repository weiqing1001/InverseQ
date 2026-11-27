#Makefile for ...su/main
include $(CWPROOT)/src/Makefile.config 
	#$B/newstabilized_amp.0710 \

D = $L/libcwp.a $L/libpar.a $L/libsu.a
B = .

LFLAGS= $(PRELFLAGS) -L$L -lsu -lpar -lcwp -lm $(POSTLFLAGS)

#OPTC = -g

PROGS =			\
	$B/selfcontrol 


INSTALL	:	$(PROGS)
	@-rm -f INSTALL
	@touch $@


$(PROGS):	$(CTARGET) $D 
	-$(CC) $(CFLAGS) $(@F).c $(LFLAGS) -o $@
	@$(MCHMODLINE)
	@echo $(@F) installed in $B

remake	:
	-rm -f $(PROGS) INSTALL
	$(MAKE) 
	
clean::
	rm -f a.out junk* JUNK* core
