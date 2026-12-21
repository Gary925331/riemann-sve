FROM alpine:3.20
RUN apk add --no-cache libgomp
RUN apk add --no-cache build-base
WORKDIR /usr/src/app
COPY makefile *.c ./
RUN make
ENTRYPOINT ["/usr/src/app/main"]
CMD ["1", "0", "1"]
