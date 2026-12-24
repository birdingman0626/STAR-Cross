// pubsetbuf is a no-op on MSVC's stringstream, hence these streambufs over external buffers.

#ifndef FIXED_STREAM_BUF_H
#define FIXED_STREAM_BUF_H

#include <streambuf>
#include <istream>
#include <ostream>

class FixedInputBuf : public std::streambuf {
public:
    FixedInputBuf() {}

    void setBuffer(char *buf, std::streamsize size) {
        setg(buf, buf, buf + size);
    }

    void rewind() {
        if (eback())
            setg(eback(), eback(), egptr());
    }

    char* current() const {return gptr();}
    char* end() const {return egptr();}
    void advanceTo(char* p) {setg(eback(), p, egptr());}

protected:
    pos_type seekoff(off_type off, std::ios_base::seekdir dir,
                     std::ios_base::openmode  = std::ios_base::in) override {
        char *newpos;
        if (dir == std::ios_base::beg)
            newpos = eback() + off;
        else if (dir == std::ios_base::cur)
            newpos = gptr() + off;
        else
            newpos = egptr() + off;

        if (newpos < eback() || newpos > egptr())
            return pos_type(off_type(-1));
        setg(eback(), newpos, egptr());
        return pos_type(newpos - eback());
    }

    pos_type seekpos(pos_type pos,
                     std::ios_base::openmode which = std::ios_base::in) override {
        return seekoff(off_type(pos), std::ios_base::beg, which);
    }
};

class FixedOutputBuf : public std::streambuf {
public:
    FixedOutputBuf() {}

    void setBuffer(char *buf, std::streamsize size) {
        setp(buf, buf + size);
    }

    void rewind() {
        if (pbase())
            setp(pbase(), epptr());
    }

    std::streamsize written() const {
        return pptr() - pbase();
    }

protected:
    pos_type seekoff(off_type off, std::ios_base::seekdir dir,
                     std::ios_base::openmode  = std::ios_base::out) override {
        char *newpos;
        if (dir == std::ios_base::beg)
            newpos = pbase() + off;
        else if (dir == std::ios_base::cur)
            newpos = pptr() + off;
        else
            newpos = epptr() + off;

        if (newpos < pbase() || newpos > epptr())
            return pos_type(off_type(-1));
        setp(pbase(), epptr());
        pbump((int)(newpos - pbase()));
        return pos_type(newpos - pbase());
    }

    pos_type seekpos(pos_type pos,
                     std::ios_base::openmode which = std::ios_base::out) override {
        return seekoff(off_type(pos), std::ios_base::beg, which);
    }
};

class FixedIStream : public std::istream {
    FixedInputBuf _buf;
public:
    FixedIStream() : std::istream(&_buf) {}

    void setBuffer(char *buf, std::streamsize size) {
        _buf.setBuffer(buf, size);
        clear();
    }

    void rewind() {
        _buf.rewind();
        clear();
    }
};

class FixedOStream : public std::ostream {
    FixedOutputBuf _buf;
public:
    FixedOStream() : std::ostream(&_buf) {}

    void setBuffer(char *buf, std::streamsize size) {
        _buf.setBuffer(buf, size);
        clear();
    }

    void rewind() {
        _buf.rewind();
        clear();
    }

    std::streamsize written() const {
        return _buf.written();
    }
};

#endif
