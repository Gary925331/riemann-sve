FROM gcc:13
WORKDIR /usr/src/app
COPY makefile *.c ./
RUN make
ENTRYPOINT ["/usr/src/app/main"]
CMD ["1", "0", "1"]
